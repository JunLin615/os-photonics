"""Synthetic post-shift contact and independent flux and phase checks."""
import json
import math
import subprocess
import sys

import numpy as np

from os_photonics import hybrid_slide as slide, hybrid_radiation


def z(array):
    return np.asarray(array) @ [1,1j]


case = slide.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_slide"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="computed"
assert any(s.get("rejected") for s in out["steps"])
np.testing.assert_allclose(out["steps"][-1]["time_s"],sum(v["duration_s"] for v in case["intervals"]))
C = np.asarray(case["capacity_J_K"])
for i,s in enumerate(out["steps"]):
    solid = s["returned"]["shared_solid"]
    moved = np.asarray(solid["mechanical"]["deformed_m"])
    for stop,width in zip(solid["stops"],[168,136]):
        np.testing.assert_allclose(stop["overlap_m2"],250e-18*width,rtol=1e-12)
        for v in stop["nodes"]:
            row = np.asarray(v["normal_weights"])
            np.testing.assert_allclose(row@moved,[0,0,v["residual_gap_m"]],atol=1e-20)
            assert v["residual_gap_m"]>=-1e-18
    assert abs(s["net_contact_N"])<1e-19 and s["max_contact_work_error_J"]<1e-24
    line, = s["receiver"]["lines"]
    row, = s["returned"]["report"]["samples"]
    S = z(row["S"])
    total = S.conj().T@S
    for loss in [*row["absorption"],*row["lead_absorption"].values(),*row["radiation"].values()]:
        total += z(loss)
    np.testing.assert_allclose(total,np.eye(4),atol=1e-7)
    for name,port in row.get("gap_ports",{}).items():
        A = z(port)
        np.testing.assert_allclose(A.conj().T@A,z(row["radiation"][name]),atol=1e-16)
    heat = sum(s["mapping"]["covered_heat_W"])
    print(s["time_s"],[sum(v["closed"] for v in a["nodes"]) for a in solid["stops"]],
          max(s["temperature_K"]),heat,line["balance_W"])
    if "thermal" in s:
        assert s["change_K"]<=case["max_step_K"]
        audit, = s["thermal"]["intervals"]
        dT = np.asarray(out["steps"][i+1]["temperature_K"])-s["temperature_K"]
        np.testing.assert_allclose(C@dT,s["duration_s"]*heat-audit["environment_J"],atol=1e-23)

# Independent multiple-return series at the grazing pole.
gap = case["band"]["parameters"]["layers"][0]
spec = case["edge_returns"][0]
k = math.tau/1550
args = [160,160],k,2,"both"
A,B,P = hybrid_radiation.gap(dict(gap,edge_return=dict(spec,amplitude=[0,0])),*args)
U,V,Q = hybrid_radiation.gap(dict(gap,edge_return=spec),*args)
r = complex(*spec["amplitude"])
rho = r*np.exp(2j*k*spec["distance_nm"])
f = sum((-rho)**n for n in range(60))
np.testing.assert_allclose(Q,P*f*math.sqrt(1-abs(r)**2),atol=1e-13)
np.testing.assert_allclose(U+V,A+B,atol=1e-12)
np.testing.assert_allclose(U-A,-2*rho*f*(P.conj().T@P),atol=1e-12)

case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
missing = slide.solve(**case)
assert missing["status"]=="incomplete" and missing["mapping"]["receiver"]["uncovered_incident_power"]==9e-6
try:
    slide.reaction(np.zeros((1,1)),np.array([-1e-9]),1e-18)
except slide.Unresolved:
    pass
else:
    raise AssertionError("rigid penetration")

# Reordering and rank changes must preserve a complete two-dimensional
# block or explicitly decline it. Independent orthogonal test vectors.
from os_photonics.hybrid_band import _retain
basis = np.eye(3)
args = [[2],[]],[2,0],.95
matrix,scores,order = _retain(basis[:2],basis[[2,1,0]],args[0],[[1,1,1],[]],*args[1:],True)
assert order==[1,2]
np.testing.assert_allclose(matrix.T@basis[[2,1,0]],basis[:2])
assert _retain(basis[:2],basis[:1],args[0],[[1],[]],*args[1:],True)=="missing_matched_block"
