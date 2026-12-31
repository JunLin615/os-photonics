"""Independent vector echoes, heat integration, snap and contact checks."""
import json
import math
import subprocess
import sys
import numpy as np
from scipy.integrate import solve_ivp
from os_photonics import hybrid_track as tr, hybrid_radiation


def z(x):
    return np.asarray(x)@[1,1j]


def axial(solid):
    # Under transverse clamps P1 reduces to one scalar per node. Rebuild
    # stiffness and thermal loads directly from isotropic strain energy.
    b = solid["solid"]
    xyz = np.asarray(b["nodes_m"])
    K = np.zeros((len(xyz),len(xyz)))
    f = np.asarray(b["loads_N"])[:,2].copy()
    for tet,m in zip(b["tetrahedra"],b["material_ids"]):
        dT = np.mean(np.asarray(b["delta_K"])[tet])
        mat = b["materials"][m]
        E,nu = mat["E_Pa"],mat["nu"]
        mu = E/(2*(1+nu))
        lam = 2*mu*nu/(1-2*nu)
        X = np.column_stack([np.ones(4),xyz[tet]])
        volume = abs(np.linalg.det(X))/6
        grad = np.linalg.inv(X)[1:]
        K[np.ix_(tet,tet)] += volume*grad.T@np.diag([mu,mu,lam+2*mu])@grad
        f[tet] += volume*(3*lam+2*mu)*mat["alpha_per_K"]*dT*grad[2]
    free = [j for j in range(len(f)) if 3*j+2 not in b["fixed"]]
    return free,np.linalg.solve(K[np.ix_(free,free)],f[free])


case = tr.example()
p = case["band"]["parameters"]
layer = p["layers"][0]
k = math.tau/1550
spec = case["edge_returns"][0]
args = p["scale_nm"],k,2,"both"
A,B,P = hybrid_radiation.gap(dict(layer,edge_return=dict(amplitude=[0,0],distance_nm=0)),*args)
X,Y,Q = hybrid_radiation.gap(dict(layer,edge_return=spec),*args)
phase = np.diag(np.exp(1j*k*np.asarray(spec["distance_nm"])))
R = phase@z(spec["matrix"])@phase
h = len(P)//2
basis = np.vstack([P[:h]-P[h:],-1j*(P[:h]+P[h:])])/math.sqrt(2)
incoming = np.vstack([math.cos(.3)*basis,math.sin(.3)*basis])
terms = [incoming]
for j in range(50):
    terms.append(-R@terms[-1])
out = sum(terms)
np.testing.assert_allclose(X+Y,A+B,atol=1e-11)
np.testing.assert_allclose(X-A,-2*incoming.T@R@out,atol=1e-11)
np.testing.assert_allclose(Q.conj().T@Q,out.conj().T@out-(R@out).conj().T@(R@out),atol=1e-11)
try:
    tr.vector_load(P,k,**dict(spec,matrix=np.stack([np.eye(len(R)),np.zeros_like(R.real)],axis=-1)))
except ValueError:
    pass
else:
    raise AssertionError("noncontracting loop")

result = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_track"],
                    input=json.dumps(case).encode()))
assert result["status"]=="computed",result["status"]
assert {"snap","opening"}<={e["kind"] for e in result["events"]}
assert all(e["bracket_s"][1]-e["bracket_s"][0]<=case["event_tol_s"] for e in result["events"])
C = np.asarray(case["capacity_J_K"])
steps = result["steps"]
assert steps[-1]["time_s"]==case["intervals"][0]["duration_s"]
returns = []
for i,s in enumerate(steps):
    mount = s["mount"]
    roots = np.roots([1,0,-1,-mount["bias"]])
    np.testing.assert_allclose([r["q"] for r in mount["states"]],sorted(r.real for r in roots if abs(r.imag)<1e-8))
    np.testing.assert_allclose(s["offsets_nm"][1][0],55+30*s["time_s"]/steps[-1]["time_s"]+3*mount["q"])
    solid = s["returned"]["shared_solid"]
    ids,u = axial(solid)
    np.testing.assert_allclose(np.asarray(solid["mechanical"]["displacement_m"])[ids,2],u,atol=1e-20)
    np.testing.assert_allclose(solid["stops"][0]["overlap_m2"],(250-s["offsets_nm"][1][0])*250e-18)
    assert abs(s["net_contact_N"])<1e-19 and s["max_contact_work_error_J"]<1e-24
    assert abs(s["receiver"]["lines"][0]["balance_W"])<1e-12
    row, = s["returned"]["report"]["samples"]
    for key,waves in s["ports"][0]["edge_waves"].items():
        emitted,back = z(waves["emitted"]),z(waves["returned"])
        returns.append(np.linalg.norm(back))
        np.testing.assert_allclose(emitted.conj().T@emitted-back.conj().T@back,z(row["radiation"][key]),atol=1e-13)
    print(s["time_s"],mount["q"],sum(s["mapping"]["covered_heat_W"]),s["receiver"]["lines"][0]["balance_W"])
    if "thermal" in s:
        def rhs(t,T):
            heat = np.array(s["mapping"]["covered_heat_W"])
            for a,b,g in s["network"]["links"]:
                flow = g*(T[a]-T[b])
                heat[a] -= flow
                heat[b] += flow
            for a,g,bath in s["network"]["convection"]:
                heat[a] += g*(bath-T[a])
            return heat/C
        check = solve_ivp(rhs,[0,s["duration_s"]],s["temperature_K"],atol=1e-11,rtol=1e-11)
        np.testing.assert_allclose(check.y[:,-1],steps[i+1]["temperature_K"],atol=1e-7,rtol=0)
assert max(returns)>0
case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
missing = tr.solve(**case)
assert missing["status"]=="incomplete"
assert missing["attempt"]["mapping"]["receiver"]["uncovered_incident_power"]==9e-6
assert missing["attempt_ports"][0]["native_counts"]==[2,2]
case["receiver"]["lines"][0]["frequency_Hz"] = "194e12"
p["scale_nm"] = [160,160]
rank = tr.solve(**case)
assert rank["status"]=="incomplete"
assert rank["attempt_ports"][0]["trial_counts"]["base"]==[0,0]
print(result["events"],rank["attempt_ports"][0]["trial_counts"])
