"""Analytic transport, resonator and rigid heat exchange. Synthetic only."""
import json
import numpy as np
from os_photonics import space_guide as sg, port_receiver

case = dict(points_nm=[[0,0,0],[0,0,500],[500,0,500],[500,500,500]], up=[0,1,0],
            wavelength_nm=1000, modes=["x","y"], roll_rad=[0,.2,np.pi/2],
            segments=[dict(n_eff=[[1,0],[1,0]])]*3, incident=[[1,0],[0,0],[0,0],[0,0]])
report = json.loads(json.dumps(sg.solve(**case), allow_nan=False))
for f in report["frames"]:
    r = np.array(f["local_to_world"])
    np.testing.assert_allclose(r.T@r, np.eye(3), atol=1e-14)
    assert np.linalg.det(r) > .999999
# Parallel transport sends x to -z, measured as -local y, three half waves.
np.testing.assert_allclose(report["outgoing"], [[0,0]]*3+[[1,0]], atol=1e-14)
np.testing.assert_allclose(np.array(report["frames"][-1]["local_to_world"])[:,1], [0,0,1], atol=1e-14)
sample = report["samples"][0]
read = port_receiver.solve(report=report, source="synthetic", channels=sample["channels"],
                           reference_planes_nm=sample["reference_planes_nm"], phase="exp(-iwt)",
                           power_unit="W", lines=[dict(frequency_Hz="299792458000000",
                                                      incident=case["incident"])])
np.testing.assert_allclose(read["output_power"], [0,0,0,1], atol=1e-14)
heat = sg.heat(report["frames"], [dict(segment=2, center_nm=[5,10,100], size_nm=[2,4,8], power_W=.4)])
np.testing.assert_allclose(heat["boxes"][0]["center_m"], np.array([495,100,510])*1e-9)
assert heat["total_W"] == .4

# Two mirrors with 0.6 reflection and 0.8i transmission, separated by a lossy joint.
mirror = dict(S=[[[.6,0],[0,1.6]],[[0,.4],[.6,0]]], unit_W=[1,4])
p = .7j
joint = dict(S=[[[0,0],[0,.7]],[[0,.7],[0,0]]])
resonator = dict(case, points_nm=case["points_nm"][:3], roll_rad=None, modes=["a"],
                 segments=[mirror,mirror], joints=[joint], incident=[[1,0],[0,0]])
r = sg.solve(**resonator)
t = -.64*p/(1-.36*p*p)
reflection = .6+.6*p*t
np.testing.assert_allclose([complex(*z) for z in r["outgoing"]], [reflection,t])
np.testing.assert_allclose([b["deficit_W"] for b in r["blocks"]],
                           [0,1-abs(t)**2-abs(reflection)**2,0], atol=1e-14)
perfect = dict(S=[[[1,0],[0,0]],[[0,0],[1,0]]])
assert sg.solve(**dict(resonator, joints=[perfect], segments=[perfect]*2))["status"] == "unresolved_connection"
for bad in (dict(up=[0,0,1]), dict(points_nm=[[0,0,0],[0,0,1],[0,0,0]]),
            dict(joints=None), dict(joints=[dict(S=mirror["S"])])):
    try:
        sg.solve(**dict(resonator, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
print(read["output_power"], r["blocks"][1]["deficit_W"])
