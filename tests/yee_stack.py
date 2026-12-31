"""Installed open stratified response, nodal interface and port checks."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee_stack as stack, yee_remote

cmd = [sys.executable,"-BI","-m","os_photonics.yee_stack"]
raw = subprocess.check_output(cmd+["--example"])
case = json.loads(raw)
result = json.loads(subprocess.check_output(cmd,input=raw))
assert result["status"]=="computed"
assert result["energy"]["x"]["substrate_supercritical_J_Hz"]>0

# Solve a separate three-node interface problem in physical E values.
# Each adjacent interval contributes a scaled second difference and half mass.
t = .57
for rho in (.2,.63,.79,1.1):
    eps = np.array([1,1.69,2.25])
    p2 = eps*t*t-rho*rho
    q = np.arccos(1-p2/2+0j)
    q = np.where(q.imag<0,-q,q)
    _,_,r = stack._waves(t,rho**2,case["layers"])
    for j,a in enumerate((np.ones(3),eps*t*t/p2)):
        matrix = np.zeros((3,3),complex)
        for i,(left,right) in enumerate(((0,1),(1,1),(1,2))):
            for k,step in ((left,-1),(right,1)):
                matrix[i,i] += a[k]*(p2[k]/2-1)
                if 0<=i+step<3:
                    matrix[i,i+step] += a[k]
                else:
                    matrix[i,i] += a[k]*np.exp(1j*q[k])
        reflection = np.linalg.solve(matrix,[2j*a[0]*np.sin(q[0]),0,0])[0]-1
        np.testing.assert_allclose(r[j],reflection,atol=1e-13)

window, = case.pop("windows")
drives = case["excitations"]
drives["sum"] = drives["x"]+drives["y"]
drives["z"] = [dict(drives["x"][0],axis="z",ijk=[2,2,1])]
summary,read = stack.prepare(**dict(case,nodes=48))
for name,d in summary["energy"].items():
    print(name,d)
    assert d["relative_residual"]<1e-12
    assert abs(d["balance_J_Hz"])<2e-8*d["source_J_Hz"]
    assert d["voxel_heat_J_Hz"]>0
windows = read(**window)
x,y,total = (windows[k]["signal"] for k in ("x","y","sum"))
for f in x:
    np.testing.assert_allclose(np.array(x[f])+y[f],total[f],rtol=1e-9)
    approx = result["windows"][0]["x"]["signal"][f]
    assert np.linalg.norm(np.array(approx)-x[f])<2e-6*np.linalg.norm(x[f])
# Nonorthogonal and repeated templates recover the second column.
ports = dict(x=x,mix=total,copy=x)
w = read(**dict(window,ports=ports))["y"]
r = w["receiver"]
assert r["vacuum_minus_outward_window_J_Hz"]>0
joint = r["joint"]
assert joint["status"]=="computed" and joint["rank"]==2
fit = joint["signal"]
np.testing.assert_allclose(fit["coefficients"],[[-.5,0],[1,0],[-.5,0]],atol=1e-11)
np.testing.assert_allclose(fit["projected_J_Hz"],r["signal"]["signed_J_Hz"],rtol=1e-12)
assert abs(fit["complement_J_Hz"])<1e-60
electric = dict(x,H_A_s_m=np.zeros_like(x["H_A_s_m"]).tolist())
assert stack.project(window=w,pitch_nm=50,ports={"a":electric})["status"]=="unresolved"

# Remove all background contrast. Compare absolute fields with the existing
# free-space problem including independent source work and shell power.
vacuum = dict(case,layers=[dict(epsilon_r=1)])
s,reader = stack.prepare(**vacuum)
free = dict(case,drives=drives["x"])
for k in ("layers","interface","excitations"):
    del free[k]
ref = yee_remote.solve(**free,windows=[dict(window,axis="z")])
for f in x:
    np.testing.assert_allclose(reader(**window)["x"]["signal"][f],
                               ref["windows"][0]["signal"][f],rtol=1e-9)
d = s["energy"]["x"]
np.testing.assert_allclose(d["vacuum_J_Hz"]+d["substrate_cone_J_Hz"],
                           ref["energy"]["radiated_J_Hz"],rtol=1e-10)
for bad in (dict(interface=4),dict(layers=[dict(epsilon_r=3,cells=1),dict(epsilon_r=2)])):
    with np.testing.assert_raises(ValueError):
        stack.prepare(**dict(case,**bad))
assert stack.prepare(**dict(case,wavelength_nm=450))[1] is None
