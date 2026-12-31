"""Closed external channels, independent angular projection and frozen replay."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import patch_motion, patch_return as r


def unpack(p):
    return np.asarray(p)@[1,1j]


def shell(hot):
    # Independent full-sphere (unsplit polar quadrature), Gram-Schmidt
    # and explicit transverse Fourier sum from the induced polarization.
    line = hot["lines"][0]
    result = hot["results"][0]["fine"]
    h = hot["job"]["case"]["pitch_nm"]
    t = 2*np.pi*h/line["wavelength_nm"]
    z,w = np.polynomial.legendre.leggauss(24)
    xy = np.sqrt(1-z[:,None]**2)*np.exp(2j*np.pi*np.arange(51)/51)
    n = np.column_stack((xy.real.ravel(),xy.imag.ravel(),np.repeat(z,51)))
    w = np.repeat(w,51)[:,None]*2*np.pi/51
    q = 2*np.arcsin(t*n/2)
    profiles = []
    def dot(a,b):
        return np.sum(w*a.conj()*b)
    for lobes in line["external"]["modes"]:
        x = sum(np.exp(l["concentration"]*(n@l["axis"]-1)-
                       1j*(q@l["center_nm"])/h)[:,None]*unpack(l["polarization"]) for l in lobes)
        x = np.cross(n,np.cross(x,n))
        for u in profiles:
            x -= u*dot(u,x)
        profiles.append(x/np.sqrt(dot(x,x)))
    chi = np.zeros(len(hot["cells"]),complex)
    for p,value in zip(hot["parts"],line["indices"]):
        chi[p["cell"]] += (complex(*value)**2-1)*p["volume_nm3"]/h**3
    spectrum = np.zeros_like(n,complex)
    for (xyz,j),e in zip(hot["edges"],unpack(result["edge_E_V_m"])):
        near = np.abs(2*np.array(hot["cells"])-xyz)
        total = chi[(near==1-np.eye(3)[j]).all(1)].sum()/4
        spectrum[:,j] += np.exp(-.5j*(q@xyz))*e*total
    spectrum = np.cross(n,np.cross(spectrum,n))
    spectrum *= (h*1e-9*t*t/(4*np.pi))/np.sqrt(2*376.730313668*np.cos(q/2).prod(1)[:,None])
    ports = result["ports"]
    spectrum += sum(a*u for a,u in zip(unpack(ports["incoming_sqrt_W"]),profiles))
    out = np.array([dot(u,spectrum) for u in profiles])
    close(out,unpack(ports["outgoing_sqrt_W"]),atol=1e-12)
    close(dot(spectrum,spectrum).real+sum(result["part_W"]),ports["incoming_W"],atol=1e-13)
    print("independent outgoing sqrt W",out)


job = r.example()
with TemporaryDirectory() as d:
    directory = Path(d)/"fields"
    assert r.write(directory,pairs=1,**job)["status"]=="paused"
    run = r.resume(directory,**job)
    assert run["status"]=="computed"
    for step in run["history"]:
        q = step["ledger"]
        close(q["imbalance_J"],0,atol=1e-26)
        close(q["conjugacy_W_K"],0,atol=1e-17)
        for l in q["lines"]:
            close(l["source_W"],l["reflected_W"]+l["negative_z_W"]+l["positive_z_W"]+
                  l["mapped_W"]+l["omitted_W"],rtol=1e-9,atol=0)
    path = directory/"000000000.zip"
    hot = patch_motion.read(path,1,line=0)
    shell(hot)
    bank = hot["results"][0]["fine"]["bank"]
    S = unpack(bank["scattering"])
    drive = [[.003,.004],[-.002,.006]]
    matrix = [[[0,0],[-.5,0]],[[0,.4],[0,0]]]
    new = r.redrive(path,1,0,drive_sqrt_W=drive,return_matrix=matrix)
    assert new["status"]=="frozen_only"
    l = new["ledger"]["lines"][0]
    close(sum(new["power_W"]),l["mapped_W"],atol=1e-22)
    p = l["ports"]
    # These deliberately crossed paths have diagonal transmission roots.
    a = np.sqrt([.75,.84])*unpack(drive)
    total = a.copy()
    for i in range(60):
        a = unpack(matrix)@S@a
        total += a
    b = S@total
    out = np.sqrt([.84,.75])*b-unpack(matrix).conj().T@unpack(drive)
    close(total,unpack(p["incoming_sqrt_W"]),atol=1e-16)
    close(out,unpack(p["reflected_sqrt_W"]),atol=1e-16)
    close(np.angle(out/unpack(drive)),p["reflection_rad"])
    print("redrive phase rad",p["reflection_rad"],"return W",p["returned_W"])
    # Reassemble the hot geometry, mechanics and optical solve independently.
    changed = r.example()
    changed["initial_node_K"] = new["used_K"]
    changed["intervals"] = changed["intervals"][:1]
    changed["intervals"][0]["power_scales"] = [1,0]
    ext = changed["case"]["lines"][0]["external"]
    ext.update(drive_sqrt_W=drive,return_matrix=matrix)
    raw = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_return"],
                                  input=json.dumps(changed).encode())
    fresh = json.loads(raw)
    assert fresh["status"]=="computed"
    close(fresh["history"][0]["power_W"],new["power_W"],atol=1e-21)
    try:
        r.redrive(path,1,0,drive_sqrt_W=drive,return_matrix=(3*np.array(matrix)).tolist())
        raise AssertionError("gain accepted")
    except ValueError:
        pass
    print("max balance W",max(abs(l["balance_W"]) for step in run["history"]
                              for l in step["ledger"]["lines"]))
    print("window",run["history"][0]["ledger"]["mapped_W"],
          run["history"][0]["ledger"]["omitted_W"],max(run["history"][1]["end_K"]))

# Keep the physical illumination and geometry fixed as the lattice changes.
for h in (40,30,25):
    full = r.example()
    del full["window"]
    full["case"]["pitch_nm"] = h
    full["intervals"] = full["intervals"][:1]
    trial = r.solve(**full)
    assert trial["status"]=="computed"
    first = trial["history"][0]["ledger"]
    assert first["omitted_W"]==0
    print("full",h,first["mapped_W"],max(trial["state"]["node_K"]))
    if h==40:
        crop = run["history"][0]["ledger"]
        close(first["mapped_W"],crop["mapped_W"]+crop["omitted_W"],atol=0)
assert r.solve(**dict(job,max_omitted_W=0))["status"]=="outside_window_budget"
assert r.solve(**dict(job,tolerance_K=1e-5,max_depth=0))["status"]=="unresolved_time"
