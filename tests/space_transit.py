"""Independent moving-interferometer clocks, polarization, and checkpoint checks."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_motion, space_transit

C = 299792458000.
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_transit"]
job = space_transit.example()
assert job == json.loads(subprocess.check_output(cmd+["--example"]))
out = space_transit.solve(**job)
assert out == json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True))
assert out["status"] == "solved" and len(out["arrivals"]) == 4

for row in out["arrivals"]:
    # Extra glass round trip adds 36 micrometres of optical path.
    j = row["branch"]
    length = .066+.036*j
    at = (.04*row["pulse"]+length)/(C-3e6)
    angle = at*1e9
    expected = (.96*.04**j*np.exp(2j*np.pi*(length+at*3e6)/.0006)
                * np.array([np.cos(angle), -np.sin(angle)]))
    field = np.array(row["field_sqrt_W"])[0, 0]
    np.testing.assert_allclose(field[:, 0]+1j*field[:, 1], expected, atol=1e-12, rtol=0)
    np.testing.assert_allclose(row["arrival_s"], at, atol=0, rtol=1e-14)
    assert max(abs(step["clock_error_s"]) for step in row["path"]) < 1e-26
    print("arrival", j, row["arrival_s"], row["retained_W"])

# Translating the plate changes every interception, including both repeated faces.
plate = deepcopy(job)
plate["bodies"][0].update(members=["P"], rotation_rad=[[0]*3]*4)
for row in space_transit.solve(**plate)["arrivals"]:
    t = row["pulse"]*.04/C
    x = 0.
    for step in row["path"][:-1]:
        front = step["name"][1] == "front"
        speed = C if x == 0 else C/1.5*(-1 if front else 1)
        t = ((.024 if front else .036)-x+speed*t)/(speed-3e6)
        x = (.024 if front else .036)+t*3e6
        np.testing.assert_allclose(step["time_s"], t, rtol=1e-14, atol=0)
    np.testing.assert_allclose(row["arrival_s"], t+(.06-x)/C, rtol=1e-14, atol=0)

# Rotate a displaced detector about a remote pivot. Independently evaluate
# the plane at the reported time, including the off-axis reference distance.
tilt = deepcopy(job)
tilt["bodies"][0].update(pivot_mm=[0, .001, 0], offset_mm=[[0]*3]*4,
                         rotation_rad=[[0, 0, 1e10*t] for t in job["times_s"]])
result = space_transit.solve(**tilt)
assert result["status"] == "solved"
for row in result["arrivals"]:
    t = row["arrival_s"]
    angle = t*1e10
    x = C*t-.04*row["pulse"]-.006-.036*row["branch"]
    assert abs(x*np.cos(angle)-.001*np.sin(angle)-.06) < 1e-15
    assert abs((row["origin_reference_s"]-t)*C+x-.06*np.cos(angle)-.001*np.sin(angle)) < 1e-15

# A detector racing the wavefront is unresolved. A detector simply outside
# the supplied timeline remains in flight. No static fallback on either path.
fast = deepcopy(job)
fast["bodies"][0].update(rotation_rad=[[0]*3]*4,
                         offset_mm=[[C*t, 0, 0] for t in job["times_s"]])
assert space_transit.solve(**fast)["status"] == "unresolved_crossing"
fast["bodies"][0]["offset_mm"] = [[1, 0, 0]]*4
assert space_transit.solve(**fast)["status"] == "in_flight"

for module, case, n in [(space_transit, job, 3), (space_motion, space_motion.example(), 6)]:
    reference = module.solve(**case)
    resume = None
    for k in range(1, n):
        part = module.solve(**case, stop_at=k, resume=resume)
        assert part["status"] == "paused"
        resume = json.loads(json.dumps(part["checkpoint"]))
        if module is space_motion:
            assert abs(part["budget"]["flight_check_J"]) < 1e-26
        else:
            assert len(part["arrivals"]) == k-1
    assert module.solve(**case, resume=resume) == reference
    resume["frame"] = 1
    try:
        module.solve(**case, resume=resume)
    except ValueError:
        pass
    else:
        raise AssertionError("altered checkpoint accepted")
    print(module.__name__, n-1, "resumes equal uninterrupted run")

# Held rotation about the optical axis rotates the analyzer basis by pi/3.
held = space_motion.example()
held["frames"] = held["frames"][:1]
held["windows"] = []
baseline = space_motion.solve(**held)
held["frames"][0].update(pivot_mm=[[0]*3]*2, rotation_rad=[[np.pi/3, 0, 0]]*2)
rotated = space_motion.solve(**held)
assert rotated["status"] == "solved"
np.testing.assert_allclose(rotated["flights"][0]["field"],
                           np.asarray(baseline["flights"][0]["field"])*.5, atol=1e-14, rtol=0)
