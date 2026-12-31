"""Synthetic research camera, independent limiting cases and adverse inputs."""
from copy import deepcopy
import json
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
from scipy.special import ndtr

from os_photonics import space_plate as s
from os_photonics.space_paths import C
from os_photonics.space_shutter import _Nodes, _receive

check = np.testing.assert_allclose

# Uniform source strip, independent limiting 1D solution w=k*x*(L-x)/2.
strip = s.bend(excess_K=[[[2.]]*101], pitch_nm=10., modes_xy=[81, 501],
               curvature_per_nm_K=.001, xy_nm=[[-5, 0], [0, 0], [2, 0]])
check(strip["sag_nm"][0], [0., .025, .021], atol=7e-5)
check(np.array(strip["gradient"])[0, :, 0], [.01, 0., -.004], atol=8e-5)

# Projected flux through z=.2x. Include surface Jacobian and local normal.
direction = np.array([.6, 0., .8])
frame = np.array([[.8, 0.], [0., 1.], [-.6, 0.]])
state = (-direction, direction, "air", np.array([[[0., 1.]]]), frame, None, [])
clock = np.array([0., 2e-6])
motion = (clock, np.zeros((2, 3)), np.array([1., 0., 0.]), np.zeros(2))
pose = SimpleNamespace(translation=np.zeros(3), rotation=np.eye(3))
xy = np.zeros((1, 1, 2))
nodes = _Nodes(xy, np.ones((1, 1)), clock, np.zeros((2, 1, 1)), 0.,
               np.broadcast_to([.2, 0.], (2, 1, 1, 2)))
flux = _receive(state, 0., 1e-6, pose, xy, None, motion, C, .0004, 1/.0006, nodes)
check(flux["detector_J"], .8-.2*.6)

# Common thermal shift and separate charge scatters. Large deterministic scans.
samples = []
for key, sigma in [("a", 1.), ("b", 3.)]:
    for t in [298., 302.]:
        for q in [9., 11., 13.]:
            k = int(round(ndtr((q-11.-.3*(t-300))/sigma)*100000))
            samples.append(dict(mode=key, trials=100000, trips=[k],
                                charge_C=[q*1e-15], temperature_K=[t]))
fit = s.calibrate(read_K=[301.], samples=samples, confidence=.95)
# At 100k the broad setting misses the requested 0.1 fC resolution.
lo, hi = fit["sigma_C"]["b"]
assert lo[0] < 3e-15 < hi[0] and hi[0]-lo[0] > .1e-15
print("100k broad sigma width C", hi[0]-lo[0])
# Independent design with more repetitions and the same criterion.
for sample in samples:
    sigma = 1. if sample["mode"] == "a" else 3.
    q, t = sample["charge_C"][0]*1e15, sample["temperature_K"][0]
    k = int(round(ndtr((q-11.-.3*(t-300))/sigma)*400000))
    sample.update(trials=400000, trips=[k])
fit = s.calibrate(read_K=[301.], samples=samples, confidence=.95)
for (lo, hi), target in [(fit["slope_C_K"], .3), (fit["sigma_C"]["a"], 1.),
                          (fit["sigma_C"]["b"], 3.),
                          ((fit["lower_closed_C"], fit["upper_closed_C"]), 11.3)]:
    assert lo[0] < target*1e-15 < hi[0] and hi[0]-lo[0] < .1e-15
saturated = dict(samples[0], trips=[0])
assert s.calibrate(read_K=[300.], samples=[saturated], confidence=.95)["upper_closed_C"] == [None]
conflict = [saturated, dict(saturated, trips=[400000])]
assert s.calibrate(read_K=[300.], samples=conflict, confidence=.95)["inconsistent"] == [True]

# Time box at pixel 0, swapped on every return. Last echo overlaps end.
relay = s._Relay(.4, .75, [1, 0], .7, 3)
zero = np.zeros((1, 2))
_, integrate = relay([(zero, zero+1., np.array([[1., 0.]]), 0.)],
                     np.array([[0, 1]]), zero+.9, zero+1.6, zero, 1.9)
energy, gated = integrate(0., 1.9)
check(energy, [[1+.3**2*.5, .3]])
check(gated, [[.1+.3**2*.2, .3*.7]])
check(relay.flight_J, .3**2*.5+.3**3*.5)
check(relay.escape_J, energy.sum()*.1)

job = s.example()
original = deepcopy(job)
r = s.solve(**job)
assert r["status"] == "solved" and original == job
assert abs(r["optical_residual_J"]) < 1e-25
assert r["in_flight_J"] > 0 and len(r["feedback"]) > 1
check(sum(r["echo_J"])+r["detector_J"], r["all_visits_J"])
for h in r["thermal_steps"]:
    assert abs(h["residual_J"]) < 1e-26
    check(np.add(h["heat_J"], h["lateral_net_in_J"]), np.add(h["stored_J"], h["bath_J"]),
          atol=1e-28)
print(r["feedback"], r["echo_J"], r["in_flight_J"], r["optical_residual_J"],
      np.max(r["surface"]["sag_nm"]), np.sum(r["readout"]["photo_C"]),
      r["readout"]["above_threshold"])
job["pixel"].update(order=1, max_iterations=1)
assert s.solve(**job)["status"] == "unresolved_feedback"
job["trajectory"].update(angles_rad=[0., 0.], offset_mm=[[0.]*3]*2)
job["arms"][1] = deepcopy(job["arms"][0])
for a in job["arms"]:
    a["project"]["observations"][0]["aperture"]["radius_mm"] = .0007
job["pixel"].update(width_nm=[400., 400.], order=3)
gain = s.solve(**job)
assert gain["status"] == "unresolved_gain" and "readout" not in gain
job["arms"][1]["pulses"][0]["time_s"] = .9e-6
# At two slices only the second half misses. The historical single-slice
# adverse case withholds the entire pulse.
half = s.solve(**job)
assert half["status"] == "not_caught_by_end" and "readout" not in half
check(half["uncovered_source_J"], .5e-12)
job["subdivisions"] = 1
miss = json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.space_plate"],
                                          input=json.dumps(job), text=True))
assert miss["status"] == "not_caught_by_end" and "readout" not in miss
check(miss["uncovered_source_J"], 1e-12)
print(gain["detector_deficit_J"], miss["uncovered_source_J"])
