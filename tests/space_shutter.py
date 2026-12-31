"""Retarded shutter edges, analytic rotating plane wave and independent gate quadrature."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.config import NumericalConfig
from os_photonics import space_shutter as s
from os_photonics.space_paths import C

check = np.testing.assert_allclose
job = s.example()
original = deepcopy(job)
r = s.solve(**job)
assert r["status"] == "solved" and job == original
assert json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_shutter"], text=True,
    input=json.dumps(job))) == r
check(r["source_J"], 2.5e-12)
check(r["interference_J"], .5e-12)
assert r["inactive_pixels"] == 4
assert r["readout"]["above_threshold"] == [[False]*2+[True]*5+[False]*2]
# Disk edge leaves the -0.8 um sample on both passes. The later encounter
# changes the source-time membership first.
edge = (.00029+NumericalConfig().aperture_edge_tol_mm)/800
boundaries = [a["start_s"] for a in r["slices"]]
for delay in [.018/C, .102/C]:
    assert min(abs(t-edge+delay) for t in boundaries) < 1e-21
for row in r["slices"]:
    x, y = row["visits"]
    check(y["time_s"]-x["time_s"], .084/C, rtol=1e-8)
    check(x["heat_J"]+y["heat_J"], row["heat_J"])
    assert abs(row["heat_J"]+row["final_leg_J"]-row["source_J"]) < 1e-26
    assert row["clock_error_s"] < 1e-20
print(len(r["slices"]), sum(a["heat_J"] for a in r["slices"]),
      sum(a["detector_J"] for a in r["slices"]), sum(r["readout"]["photo_C"][0]))
job["project"]["observations"][0]["aperture"] = None
out = s.solve(**job)
assert out["status"] == "unresolved_gain" and "readout" not in out
print(out["status"], min(a["detector_deficit_J"] for a in out["slices"]))

# Clear plane wave. Check each pixel using the known analytic pose, the
# direction cosine Jacobian and sampled exponential response to a box.
job = deepcopy(original)
job["project"]["components"] = job["project"]["components"][:1]
job["branch"] = []
job["trajectory"]["mask_mm"] = {}
job["trajectory"]["angles_rad"] = [0., .35]
job["project"]["observations"] = [b.observation_plane(
    "D", position=(.06, 0, 0), normal=(1, 0, 0)).model_dump(mode="json", by_alias=True)]
job["electronics"]["open_s"] = [[.23e-6]*9]
out = s.solve(**job)
assert out["status"] == "solved"
for i, y in enumerate(np.arange(-4, 5)*.0004):
    tau = job["electronics"]["tau_s"][0][i]
    expected = 0.
    for row in out["slices"]:
        a, mid, z = row["arrival_s"][0][i]
        t = np.array([a, mid, z])
        angle = .35*t/2e-6
        check(t-np.linspace(row["start_s"], row["stop_s"], 3),
              (.06-y*np.sin(angle))/C, atol=1e-21, rtol=0)
        energy = row["source_J"]*np.cos(angle[1])/9
        check(row["pixel_J"][0][i], energy, rtol=1e-12)
        if tau:
            ts = a+(z-a)*(np.arange(40000)+.5)/40000
            frac = np.mean(np.exp(-np.maximum(.23e-6-ts, 0)/tau)
                           -np.exp(-np.maximum(1.3e-6-ts, 0)/tau))
        else:
            frac = max(0., min(z, 1.3e-6)-max(a, .23e-6))/(z-a)
        expected += .5*energy*frac
    check(out["readout"]["photo_C"][0][i], expected, rtol=1e-8)
# Equal and opposite, coincident fields cancel before the optics.
job["pulses"][1] = dict(job["pulses"][0],
                         field_sqrt_J=(-np.asarray(job["pulses"][0]["field_sqrt_J"])).tolist())
out = s.solve(**job)
assert out["source_J"] == 0 and out["status"] == "solved"
check(out["readout"]["photo_C"], 0.)
job["pulses"].pop()
job["trajectory"]["times_s"][-1] = .9e-6
out = s.solve(**job)
assert out["status"] == "not_caught_by_end" and "readout" not in out
check(out["uncovered_source_J"], 1e-12)
assert out["slices"][0]["uncovered_pixels"] == 9
job["trajectory"]["offset_mm"][-1] = [1e6, 0., 0.]
assert s.solve(**job)["status"] == "unresolved_crossing"
