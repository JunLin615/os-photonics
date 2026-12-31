"""Independent dipole, deformed contour, same-current pulse and window readback."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import open3d, yee_current, yee_remote, yee3d

command = [sys.executable,"-BI","-m","os_photonics.yee_remote"]
raw = subprocess.check_output(command+["--example"])
case = json.loads(raw)
a = json.loads(subprocess.check_output(command,input=raw))
windows = case.pop("windows")
assert a["status"]=="computed" and a["material_edges"]==20 and a["all_edges"]==32
assert a["grid_refinement_verified"] is False
assert abs(a["energy"]["residual_J_Hz"])<1e-8*a["energy"]["source_J_Hz"]
assert a["windows"][0]["receiver"]["signal"]["signed_J_Hz"]>0
assert a["windows"][1]["receiver"]["signal"]["signed_J_Hz"]<0
assert np.linalg.norm(a["energy"]["shell_V_s"][0][1])>0

summary,read = yee_remote.prepare(**dict(case,backend="dense"))
for spec,w in zip(windows,a["windows"]):
    n,m = spec["shape"]
    x,y = spec["first"]
    tiles = [read(**dict(spec,first=[x+i,y],shape=[j-i,m])) for i,j in [(0,3),(3,n)]]
    for label in ("signal","reference"):
        for key in ("E_V_s_m","H_A_s_m"):
            tiled = np.concatenate([item[label][key] for item in tiles],axis=1)
            full = np.asarray(w[label][key])
            assert np.linalg.norm(tiled-full)<1e-9*np.linalg.norm(full)
    # Each port is a complex overlap, including a backward reference.
    ports = yee_remote.receive(window=w,pitch_nm=50,ports={"self":w["signal"]})
    p = ports["signal"]
    np.testing.assert_allclose(p["channels"]["self"]["overlap_J_Hz"],abs(p["signed_J_Hz"]),rtol=1e-12)

for z in (1,32,300):
    with np.testing.assert_raises(ValueError):
        read(axis="z",index=z,first=[0,0],shape=[4,4])
assert yee_remote.prepare(**dict(case,wavelength_nm=450))[1] is None
assert yee_remote.prepare(**dict(case,max_iterations=1))[0]["status"]=="unresolved"

# Verify the outgoing residue and transverse quadrature against a separate
# three-dimensional contour implementation, including a diagonal displacement.
t = .57
grid = open3d._green(t,36,112)
remote = yee_remote._kernel(t,32)
for p in [(0,0,36),(36,36,36),(6,36,3)]:
    np.testing.assert_allclose(remote(p,(1,1,1)).item(),grid[p],rtol=1e-7)

# Continuum electric current Green tensor, x edge at (1,.5,.5).
drive = case["drives"][3]
assert drive["ijk"]==[1,1,1]
s,read = yee_remote.prepare(**dict(case,cells=[],pitch_nm=15,drives=[drive],nodes=32))
out = read(axis="z",index=64,first=[1,1],shape=[1,1])["signal"]
dt = s["dt_s"]
phase = 2*np.pi*yee3d.C*dt/550e-9
J = dt*sum(v*np.exp(1j*phase*(i+.5)) for i,v in enumerate(drive["J_A_m2"]))
t = phase/.5
d = np.hypot(.5,63.5)
x = t*d
scale = 1j*J/(yee3d.EPS*(phase/dt))*t**2*np.exp(1j*x)/(4*np.pi*d)
for k,f,i in [("E_V_s_m",scale*(1+1j/x-1/x**2),0),
              ("H_A_s_m",scale*(1+1j/x)*63.5/d/(yee3d.C*yee3d.MU),1)]:
    y = complex(*out[k][i][0][0])
    print("continuum",k,abs(1-y/f))
    np.testing.assert_allclose(y,f,rtol=.02)

# Same history and tensor sample. Report the finite-record/PML difference
# separately from exact integration checks. No convergence threshold here.
ex = yee_current.example()
ex.update(shape=[4,4,34],planes=[dict(axis="z",index=33)],fields=True,
          method="pulse",wavelengths_nm=[550])
pulse = yee_current.solve(**ex)
for k in ("planes","modes","incident","absorber","wavelengths_nm","fields","method"):
    del ex[k]
s,read = yee_remote.prepare(**dict(ex,wavelength_nm=550,nodes=36))
window = read(axis="z",index=33,first=[0,0],shape=[4,4])
for i,key in enumerate(("reference","signal")):
    for k in ("E_V_s_m","H_A_s_m"):
        x = np.array(window[key][k])
        y = np.array(pulse["pulse_maps"][i]["planes"][0][k][0])
        print("pulse",key,k,np.linalg.norm(x-y)/np.linalg.norm(x))
