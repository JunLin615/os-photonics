"""Installed synthetic cooling, aperture phases and independent heat audit."""
import json
import math
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_wedge,hybrid_radiation


def z(a):
    return np.array(a) @ [1,1j]


case = hybrid_wedge.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_wedge"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="computed" and len(out["steps"])==4
C = np.asarray(case["capacity_J_K"])
for i,(step,closed) in enumerate(zip(out["steps"],[8,1,0,0])):
    report = step["returned"]["report"]
    nodes = [node for s in report["local_stops"] for node in s["nodes"]]
    assert sum(n["closed"] for n in nodes)==closed
    assert abs(step["net_contact_N"])<1e-19 and step["max_contact_work_error_J"]<1e-24
    assert step["max_slip_m"]>0
    assert min(n["residual_gap_m"] for n in nodes)>=-1e-18
    for n in nodes:
        p,q = np.array(step["returned"]["shared_solid"]["mechanical"]["deformed_m"])[n["nodes"]]
        np.testing.assert_allclose(q[:2]-p[:2],n["slip_m"])
    row, = report["samples"]
    line, = step["receiver"]["lines"]
    S = z(row["S"])
    np.testing.assert_allclose(S,S.T,atol=1e-7)
    total = S.conj().T @ S
    for loss in [*row["absorption"],*row["lead_absorption"].values(),*row["radiation"].values()]:
        total += z(loss)
    np.testing.assert_allclose(total,np.eye(4),atol=1e-7)
    assert len(row.get("gap_ports",{}))==(0 if i==0 else 2)
    for name,field in row.get("gap_ports",{}).items():
        P = z(field)
        np.testing.assert_allclose(P.conj().T @ P,z(row["radiation"][name]),atol=1e-16)
    heat = np.array(step["mapping"]["covered_heat_W"])
    print(closed,max(step["temperature_K"]),heat.sum(),line["balance_W"],abs(S-S.T).max())
    if "thermal" not in step:
        break
    # Reconstruct generator, diagonalize independently and compare all cells.
    dt = case["intervals"][i]["duration_s"]
    A = np.zeros((len(C),len(C)))
    b = heat.copy()
    net = step["network"]
    for a,d,g in net["links"]:
        A[a,a] += g
        A[d,d] += g
        A[a,d] -= g
        A[d,a] -= g
    for a,g,t in net["convection"]:
        A[a,a] += g
        b[a] += g*t
    eq = np.linalg.solve(A,b)
    w,U = np.linalg.eigh(A/np.sqrt(np.outer(C,C)))
    T = step["temperature_K"]
    end = eq+U @ (np.exp(-dt*w)*(U.T @ ((T-eq)*np.sqrt(C))))/np.sqrt(C)
    np.testing.assert_allclose(end,out["steps"][i+1]["temperature_K"],rtol=1e-11)
    audit, = step["thermal"]["intervals"]
    np.testing.assert_allclose(C @ (end-T),dt*heat.sum()-audit["environment_J"],atol=1e-23)
    # Check that each moving contact splits its two bulk paths in series.
    k = case["settings"]["thermal"]["k_W_mK"]
    for contact in net["contacts"]:
        a,d = contact["pair"]
        g = contact["background_W_K"]+sum(area/(r+(50e-9+h)/k[a]+(50e-9-h)/k[d])
                                           for area,h,r,_ in contact["pieces"])
        np.testing.assert_allclose(A[a,d],-g,rtol=1e-12)

# Check the complex Fourier convention against the analytic Gaussian trace.
gap = case["band"]["parameters"]["layers"][0]
scale = [160,160]
k = math.tau/1550
spec = dict(gap,opening=[dict(vertices_nm=[[-100,-100],[100,-100],[100,100],[-100,100]],
                              gap_nm=gap["length_nm"])])
args = scale,k,2,"both"
U,V = hybrid_radiation.gap(gap,*args)
A,B,P = hybrid_radiation.gap(spec,*args)
np.testing.assert_allclose([A,B],[U,V],atol=1e-12)
gaussian = 160/math.sqrt(math.pi)*math.exp(-.5*(160*k)**2)
factor = math.pi*k/math.sqrt(k*gap["length_nm"]*len(P))
np.testing.assert_allclose(P[0,[0,8]],factor*gaussian*np.array([1,-1j*math.sqrt(2)*160*k]))
spec["opening"][0]["gap_nm"] *= .5
A,B,Q = hybrid_radiation.gap(spec,*args)
assert np.linalg.norm(P-Q)>1e-3

case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
missing = hybrid_wedge.solve(**case)
assert missing["status"]=="incomplete" and not missing["steps"]
assert missing["mapping"]["receiver"]["uncovered_incident_power"]==9e-6

# Uniform slip over a square leaves a rectangular overlap. New neighbours
# must participate, even where a centroid-to-edge diagonal moves.
from os_photonics.hybrid_local import dual
match = {i:i+4 for i in range(4)}
faces = [[0,1,2],[0,2,3]]
moved = [[x+u,y,0] for u in (0,.1) for x,y in [(0,0),(1,0),(1,1),(0,1)]]
states = [dict(compression_N=1.,closed=True) for _ in match]
dual(match,faces,moved,states)
hybrid_wedge.openings(dict(nodes=states,triangles=faces),moved)
np.testing.assert_allclose(sum(v["overlap_m2"] for v in states),.9,rtol=1e-14)
assert any(p["opposite"]!=v["nodes"][1] for v in states for p in v["overlap"])
