"""Synthetic finite leads, bilateral nodal checks and absorbing support."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee_feedback as feedback, yee_stack as stack


def cli(case,*args):
    cmd = [sys.executable,"-BI","-m","os_photonics.yee_feedback",*args]
    return json.loads(subprocess.check_output(cmd,input=json.dumps(case).encode()))


def unpack(row):
    a = np.array(row)
    return a[...,0]+1j*a[...,1]


# Scalar geometric series and exact singularity.
lead = dict(length_nm=100,beta_nm_inv=[np.pi/200,np.log(2)/100])
scalar = dict(scattering=[[[1,0]]],drive_sqrt_J_Hz=[[1,0]],segments=[lead],
              reflection=[[[.6,0]]],transmission=[[[.8,0]]])
r = cli(scalar,"--connect")
np.testing.assert_allclose(unpack(r["out_sqrt_J_Hz"]),[1/1.15])
np.testing.assert_allclose(r["transmitted_J_Hz"],[(.4/1.15)**2])
with np.testing.assert_raises(ValueError):
    feedback.connect(**dict(scalar,reflection=[[[1,0]]]))
assert feedback.connect(**dict(scalar,reflection=[[[1,0]]],transmission=[[[0,0]]],
                               segments=[dict(lead,length_nm=0)]))["status"]=="unresolved"

# Independent Yee nodal equations including incoming waves at both ends.
case = feedback.example()
case["layers"].insert(1,dict(epsilon_r=[3,.4],cells=2))
out = cli(case)
s = unpack(out["scattering"])
np.testing.assert_allclose(s,s.T,atol=1e-13)
eps = np.array([1,*[2+.2j]*3,*[3+.4j]*2,1.6])
p2 = eps*case["t"]**2-case["rho"]**2
q = np.arccos(1-p2/2)
q = np.where(q.imag<0,-q,q)
heat = np.zeros(2)
for j,a in enumerate((np.ones(len(eps)),eps*case["t"]**2/p2)):
    mat = np.zeros((6,6),complex)
    for i in range(6):
        for k,step in ((i,-1),(i+1,1)):
            mat[i,i] += a[k]*(p2[k]/2-1)
            if 0<=i+step<6:
                mat[i,i+step] += a[k]
            else:
                mat[i,i] += a[k]*np.exp(1j*q[k])
    y = np.sqrt((a*np.sin(q))[[0,-1]])
    rhs = np.zeros((6,2),complex)
    rhs[[0,-1]] = np.diag(2j*y)
    field = np.linalg.solve(mat,rhs)
    np.testing.assert_allclose(field[[0,-1]]*y[:,None]-np.eye(2),s[j::2,j::2],atol=1e-13)
    f = field@unpack(out["incident_sqrt_J_Hz"])[j::2]
    work = (-a[1:-1]*abs(np.diff(f))**2
            +a[1:-1]*p2[1:-1]*(abs(f[:-1])**2+abs(f[1:])**2)/2).imag
    heat += [sum(work[:3]),sum(work[3:])]
np.testing.assert_allclose(heat,out["layer_heat_J_Hz"],atol=1e-13)
print("bilateral heat",heat,"balance",out["balance_J_Hz"])

case = stack.example()
windows = case.pop("windows")
windows.append(dict(index=11,first=[0,0],shape=[4,4]))
case.update(nodes=48,support="absorbing",depths_cells=[.5,1,3,20],
            layers=[dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[1.8,.2],cells=2),
                    dict(epsilon_r=[2,.3])])
# Independent current check, then move the formal substrate boundary
# three pitches into the same material. Finite-layer work must agree.
first = stack.solve(**case,windows=windows)
d = first["energy"]["x"]
assert abs(d["balance_J_Hz"])<2e-8*d["source_J_Hz"]
assert min(d["depth_heat_J_Hz"])>0
print("absorbing",d)
layers = case["layers"]
split = stack.prepare(**dict(case,layers=layers[:-1]+[dict(layers[-1],cells=3),layers[-1]]))[0]
np.testing.assert_allclose(split["energy"]["x"]["layer_heat_J_Hz"][-1],
                           sum(d["depth_heat_J_Hz"][:3]),rtol=1e-11)
np.testing.assert_allclose(split["energy"]["x"]["depth_flux_J_Hz"][0],
                           stack.prepare(**dict(case,depths_cells=[3.5]))[0]["energy"]["x"]["tail_heat_J_Hz"],
                           rtol=1e-11)
window = first["windows"][1]["x"]["receiver"]
assert window["plane_J_Hz"]==d["depth_flux_J_Hz"][0]
assert window["plane_minus_outward_window_J_Hz"]>0
with np.testing.assert_raises(ValueError):
    stack.prepare(**dict(case,depths_cells=[2,1]))

job = dict(case=case,windows=windows,drive_sqrt_J_Hz=[[1,0],[0,.3]],segments=[lead,lead],
           reflection=[[[0,0],[.6,0]],[[.6,0],[0,0]]],
           transmission=[[[.8,0],[0,0]],[[0,0],[.8,0]]])
result = cli(job,"--loaded")
assert result["status"]=="computed"
f = result["feedback"]
energies = result["fields"]["energy"]
print("loaded",energies,"return",f["return_J_Hz"],"transmission",f["transmitted_J_Hz"])
assert abs(result["terminal_residual_J_Hz"])<1e-13
assert abs(f["balance_J_Hz"])<1e-13
assert abs(energies["loaded"]["source_J_Hz"]/energies["matched"]["source_J_Hz"]-1)>.001
# Independently sum successive returns. Verify radiation and heat
# against total net work, not the squared unperturbed drive.
s = unpack(result["scattering"])
a = unpack(job["drive_sqrt_J_Hz"])
b = s@a
for _ in range(30):
    b = s@(a-.15*b[::-1])
np.testing.assert_allclose(b,unpack(f["out_sqrt_J_Hz"]),rtol=1e-12)
e = energies["loaded"]
np.testing.assert_allclose(sum(f["source_work_J_Hz"]),
    sum(f["transmitted_J_Hz"]+f["forward_loss_J_Hz"]+f["reverse_loss_J_Hz"])+
    e["vacuum_J_Hz"]+e["voxel_heat_J_Hz"]+sum(e["layer_heat_J_Hz"]+e["depth_heat_J_Hz"])+
    e["tail_heat_J_Hz"],rtol=2e-8)

# A stored bank is sufficient. Use its frozen column order, even if
# serialization sorted the keys of the original excitation mapping.
network = {k:v for k,v in job.items() if k not in ("case","windows")}
bank = stack.freeze(**case)
raw = cli(dict(bank=bank,**network),"--terminate")
assert raw["mixtures"]==result["fields"]["mixtures"]==result["mixtures"]
assert raw["feedback"]==result["feedback"]
assert "fields" not in raw
replay = stack.illuminate(bank=bank,mixtures=raw["mixtures"],windows=windows)
assert replay==result["fields"]
bank["payload"]["state"]["names"].reverse()
with np.testing.assert_raises(ValueError):
    feedback.terminate(bank=bank,**network)
