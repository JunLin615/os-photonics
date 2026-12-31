"""Independent interface equations, poles, heat, substrate and matched leads."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee_layers as layers, yee_stack as stack, yee_remote

case = stack.example()
case.update(nodes=48,support="passive",
            layers=[dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[1.8,.2],cells=2),
                    dict(epsilon_r=2)])
window = dict(index=14,first=[0,0],shape=[3,3])
case["windows"] = [window]
cmd = [sys.executable,"-BI","-m","os_photonics.yee_stack"]
out = json.loads(subprocess.check_output(cmd,input=json.dumps(case).encode()))
d = out["energy"]["x"]
print("loss",d)
assert d["guided_J_Hz"]==0 and min(d["layer_heat_J_Hz"])>0
assert abs(d["balance_J_Hz"])<2e-8*d["source_J_Hz"]
w = out["windows"][0]["x"]
assert w["receiver"]["substrate_minus_outward_window_J_Hz"]>0

# At each tangential node impose the sum of two half mass equations.
# This does not use any reflection or transmission recursions.
t = .61
for rho in (.21,.7,1.1,2.2):
    channels = layers.response(t=t,rho=[rho],layers=case["layers"])
    eps = np.array([1,*[3+.3j]*3,*[1.8+.2j]*2,2])
    p2 = eps*t*t-rho*rho
    q = np.arccos(1-p2/2)
    q = np.where(q.imag<0,-q,q)
    for j,a in enumerate((np.ones(len(eps)),eps*t*t/p2)):
        mat = np.zeros((6,6),complex)
        for i in range(6):
            for k,step in ((i,-1),(i+1,1)):
                mat[i,i] += a[k]*(p2[k]/2-1)
                if 0<=i+step<6:
                    mat[i,i+step] += a[k]
                else:
                    mat[i,i] += a[k]*np.exp(1j*q[k])
        field = np.linalg.solve(mat,[2j*a[0]*np.sin(q[0]),0,0,0,0,0])
        for key,value in (("reflection",field[0]-1),("transmission",field[-1])):
            np.testing.assert_allclose(complex(*channels[key][j][0]),value,rtol=1e-11)
        # Direct work of the interval stiffness and half masses.
        heat = ((-a[1:-1]*abs(np.diff(field))**2+
                 a[1:-1]*p2[1:-1]*(abs(field[:-1])**2+abs(field[1:])**2)/2).imag
                /abs(a[0]*np.sin(q[0])))
        np.testing.assert_allclose(np.array(channels["layer_heat"])[:,j,0],
                                   [sum(heat[:3]),sum(heat[3:])],rtol=1e-10)

case.pop("windows")
bank = stack.freeze(**case)
s,read = stack.reweight(bank=bank,mixtures=dict(x={"x":[1,0],"y":[0,0]}))
port = w["signal"]
lead = dict(beta_nm_inv=[np.pi/200,np.log(2)/100],length_nm=100)
r = read(**window,ports=dict(p=port),segments=dict(p=lead))["x"]["receiver"]
outlead = r["leads"]["signal"]
power = r["signal"]["signed_J_Hz"]
print("matched",power,outlead)
np.testing.assert_allclose(outlead["delivered_J_Hz"],[power/4],rtol=1e-12)
np.testing.assert_allclose(outlead["output_sqrt_J_Hz"][0][1],np.sqrt(power)/2,rtol=1e-12)
np.testing.assert_allclose(outlead["attenuation_J_Hz"],[3*power/4],rtol=1e-12)
assert stack.leads(window=w,direction=1,pitch_nm=case["pitch_nm"],ports=dict(a=port,b=port),
                   segments=dict(a=lead,b=lead))["status"]=="unresolved"

case.update(layers=[dict(epsilon_r=4,cells=8),dict(epsilon_r=1.5)])
s,_ = stack.prepare(**case)
d = s["energy"]["x"]
print("guided",d)
assert len(s["guided_modes"])==6 and min(d["modal_J_Hz"])>0
assert abs(d["balance_J_Hz"])<2e-8*d["source_J_Hz"]
# Compare both polarizations' eigenvector residues with symmetric
# real-axis limits of the plane-wave reflection coefficient.
for row in layers.poles(t=t,layers=case["layers"]):
    h = row["h"]
    step = 1e-6
    rhos = np.sqrt(t*t+(h+np.array([-step,step]))**2)
    scan = layers.response(t=t,layers=case["layers"],rho=rhos)
    left,right = scan["reflection"][row["polarization"]=="TM"]
    np.testing.assert_allclose((right[0]-left[0])*step/2,row["residue"],rtol=1e-7)

# Remove contrast. Compare the transmitted dyad with the direct free-space kernel.
case.update(layers=[dict(epsilon_r=1)],nodes=64)
s,read = stack.prepare(**case)
free = dict(case,drives=case["excitations"]["x"],backend="dense")
for k in ("layers","interface","excitations","support"):
    del free[k]
reference = yee_remote.solve(**free,windows=[dict(window,axis="z")])
for label in ("signal","reference"):
    for field,v in read(**window)["x"][label].items():
        target = np.array(reference["windows"][0][label][field])
        diff = np.linalg.norm(np.array(v)-target)/np.linalg.norm(target)
        print(label,field,diff)
        assert diff<1e-8
for bad in ([dict(epsilon_r=[1,-.2],cells=2),dict(epsilon_r=2)],[dict(epsilon_r=[2,.1])]):
    with np.testing.assert_raises(ValueError):
        stack.prepare(**dict(case,layers=bad))
