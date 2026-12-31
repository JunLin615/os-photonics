"""Independent affine energy, clipped moments, thermal integration and restarted fields."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose as close
from scipy.integrate import solve_ivp
from os_photonics import patch_conjugate as c, patch_motion as motion

job = c.example()
law = job["laws"][0]
cold = np.array([[0.,0,0],[3,0,0],[0,4,0],[0,0,5]])
moved = cold@np.array([[1,.4,-.1],[0,1,.2],[.3,0,1]])
bath = dict(axis="z",plane_nm=0,temperature_K=300,film_W_m2K=2e7)
tet = np.array([[0,1,2,3]])
net = c._thermal(cold,moved,tet,[0],[law],bath)
mass,K,g = net
grad = np.array([.2,-.4,.7])
field = moved@grad
volume = 10*(1+.03+.024)
close(field@K@field,volume*1e-9*(grad@law["tensor_W_mK"]@grad))
close(K@np.ones(4),0,atol=1e-23)
close(mass.sum(),10e-27*law["capacity_J_m3K"],atol=0)
close(g.sum(),6e-18*np.linalg.norm([.18,-.2,1])*2e7)
# A linear P1 field integrates exactly over a subcell partition. Full
# tetrahedron average equals the centroid value irrespective of clipping.
_,parts,_,_ = motion._mesh(cold,moved,tet,1.5,moments=True)
close(sum(p["volume_nm3"]*(p["basis"]@field) for p in parts),volume*field.mean())

T = field+300
P = np.array([2.,0,1,0])*1e-9
dt = 3e-12
end,ledger = c._advance(net,T,P,300,dt)
def rhs(t,y):
    return (P-K@(y-300)-g*(y-300))/mass
ref = solve_ivp(rhs,[0,dt],T,rtol=1e-12,atol=1e-12)
assert ref.success
close(end,ref.y[:,-1],atol=1e-8,rtol=0)
close(ledger["imbalance_J"],0,atol=1e-31)
print("sheared affine field, integrated W K",field@K@field,"ODE change K",end-T)

with TemporaryDirectory() as d:
    folder = Path(d)/"fields"
    paused = c.write(folder,pairs=1,**job)
    assert paused["status"]=="paused" and paused["state"]["segment"]==0
    assert paused["attempts"][0]["reason"]=="unresolved_time"
    sparse = c.receive(folder,directions=[[0,0,1]],weights_sr=[12.5],
                       mode=[[[1,0],[0,0],[0,0]]],source="extreme one-point rule")
    assert not sparse["complete"] and sparse["status"]=="unresolved_gain"
    try:
        c.resume(folder,**dict(job,tolerance_K=.1))
        raise AssertionError("changed restart accepted")
    except ValueError:
        pass
    run = c.resume(folder,**job)
    assert run["status"]=="computed"
    assert c.resume(folder,**job)==run
    print(run["attempts"])
    for j,segment in enumerate(job["intervals"]):
        steps = [r for r in run["history"] if r["segment"]==j]
        close(sum(r["duration_s"] for r in steps),segment["duration_s"],atol=0)
        print(j,max(steps[-1]["end_K"]))
    for step in run["history"]:
        q = step["ledger"]
        close(q["imbalance_J"],0,atol=1e-26)
        close(q["conjugacy_W_K"],0,atol=1e-17)
        close(sum(q["material_mapped_W"]),sum(step["power_W"]),atol=1e-20)
        close(sum(q["material_omitted_W"]),q["omitted_W"],atol=1e-20)
        assert min(q["material_omitted_nm3"])>0
    path = folder/"000000000.zip"
    hot = motion.read(path,1)
    assert len(set(hot["part_K"]))>len(job["case"]["sites"])
    # Rebuild the exchange directly from the archived primal interpolation.
    nodes = np.array(hot["step"]["mechanics"]["request"]["tetrahedra"])
    loads = np.zeros(len(job["initial_node_K"]))
    for i,p in enumerate(hot["parts"]):
        t = nodes[p["tetrahedron"]]
        w = np.array(p["basis"])
        close(w@np.array(hot["step"]["used_K"])[t],hot["part_K"][i])
        cell = hot["cells"][p["cell"]]
        if all(a<=j<b for j,a,b in zip(cell,*job["window"])):
            for r,f in zip(hot["results"],job["intervals"][0]["power_scales"]):
                loads[t] += f*w*r["fine"]["part_W"][i]
    close(loads,hot["step"]["power_W"],atol=1e-23)
    print("first omitted W",run["history"][0]["ledger"]["material_omitted_W"])
    mu,w = np.polynomial.legendre.leggauss(16)
    phi = np.arange(33)*2*np.pi/33
    v = np.sqrt(1-mu[:,None]**2)*np.exp(1j*phi)
    n = np.stack([v.real,v.imag,np.broadcast_to(mu[:,None],v.shape)],axis=-1).reshape(-1,3)
    mode = np.cross(n,[0,0,1])+1j*np.cross(n,[1,0,0])
    weight = np.repeat(w,33)*2*np.pi/33
    mask = n[:,2]>0
    exposure = c.receive(folder,directions=n[mask].tolist(),weights_sr=weight[mask].tolist(),
                         mode=np.stack([mode.real,mode.imag],axis=-1)[mask].tolist(),source="test")
    assert exposure["complete"] and exposure["status"]=="sampled"
    line = motion.angles(path,1,0,n)
    data = exposure["records"][2]
    close(weight@line["power_W_sr"],data["outgoing_W"],rtol=1e-8,atol=0)
    amp = np.array(line["amplitudes_sqrt_W_sr"])@[1,1j]
    z = np.vdot(mode[mask],weight[mask,None]*amp[mask])
    close(abs(z)**2/(weight[mask]@np.sum(abs(mode[mask])**2,axis=1)),
          data["fine"]["power_W"],atol=0)
    print("external mode J",exposure["sampled_mode_J"])
    assert all(row["fine"]["power_W"]<=row["fine"]["sampled_W"] for row in exposure["records"])
    # Independent installed CLI trajectory must reach the same final state.
    raw = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.patch_conjugate"],
                                  input=json.dumps(job).encode())
    other = json.loads(raw)
    assert other["status"]=="computed"
    close(other["state"]["node_K"],run["state"]["node_K"],atol=1e-9,rtol=0)

assert c.solve(**dict(job,max_depth=0))["status"]=="unresolved_time"
assert c.solve(**dict(job,max_omitted_W=0))["status"]=="outside_window_budget"
bad = c.solve(**dict(job,case=dict(job["case"],nodes=12)))
assert bad["status"]=="unresolved_optical"
print("unresolved 12 to 24",bad["failed"]["max_change"])
