"""Double-pass photometry, moving wavefront clocks and independent RC integration."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_photonics import space_imaging as s
from os_photonics.space_paths import C

check = np.testing.assert_allclose
job = s.example()
original = deepcopy(job)
r = s.solve(**job)
assert job == original and r["status"] == "solved"
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_imaging"]
assert json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True)) == r
a, z = r["pulses"]
# Four separate visits to two masks. First sphere cap at axial incidence.
check(a["events"][0]["heat_J"], 1e-12/9)
check(a["events"][1]["length_mm"], .002-np.sqrt(.002**2-.0004**2))
assert [e["surface"] for e in a["events"]] == (
    ["X/dump"]*2+["Y/dump"]*2+["B/face"]+["Y/dump"]*2+["X/dump"]*2)
for c, mount in job["mounts"].items():
    def temperature(t):
        value = previous = 0.
        for shot in (a, z):
            for e in shot["events"]:
                if e["surface"] == c+"/dump" and e["time_s"] <= t:
                    value *= np.exp(-.12*(e["time_s"]-previous)/1e-12)
                    value += e["heat_J"]/1e-12
                    previous = e["time_s"]
        return value*np.exp(-.12*(t-previous)/1e-12)
    check(z["shifts_mm"][c][1], .0003*temperature(z["time_s"]))
    check(r["thermal"][c]["rise_K"], temperature(2e-12))
check(sum(p["budget"]["heat_J"] for p in (a, z)),
      sum(m["absorbed_J"] for m in r["thermal"].values()))
for p in (a, z):
    assert abs(p["budget"]["prefix_residual_J"]) < 1e-26
    travel = .114+np.arange(-4, 5)*.0004*.05/np.hypot(1., .05)
    check(p["arrival_s"][0], (travel+C*p["time_s"])/(C-1e7), rtol=1e-14)
    assert p["clock_error_s"] < 1e-26
# Direct midpoint integration of detector impulse responses on each gate.
for i, tau in enumerate(job["electronics"]["tau_s"][0]):
    result = 1.4e-12*1e-9
    for p in (a, z):
        dt = 1.4e-12-p["arrival_s"][0][i]
        x = (np.arange(10000)+.5)*dt/10000
        area = 1. if tau == 0 else dt*np.mean(np.exp(-x/tau))/tau
        result += (.4+.025*i)*p["pixel_J"][0][i]*area
    check(result, r["readout"]["total_C"][0][i], rtol=2e-8)
print(r["thermal"], [p["budget"]["detector_J"] for p in (a, z)], sum(r["readout"]["photo_C"][0]))

# On an unmasked plane wave evaluate the moving carrier independently.
free = deepcopy(job)
free["branch"], free["mounts"] = [], {}
free["project"]["components"] = free["project"]["components"][:1]
free["project"]["observations"] = [b.observation_plane(
    "D", position=(.06, 0, 0), normal=(1, 0, 0)).model_dump(mode="json", by_alias=True)]
free["trajectory"] = dict(times_s=[0., 1e-13, 2e-12],
                          offset_mm=[[0]*3, [0]*3, [.000019, 0, 0]])
for p in s.solve(**free)["pulses"]:
    t = (C*p["time_s"]+.06-1.e-6)/(C-1.e7)
    check(p["arrival_s"], t, rtol=1e-14)
    v = np.asarray(p["field_sqrt_J"])@[1, 1j]
    check(v[..., 0], np.sqrt(1e-12/9)*np.exp(2j*np.pi*(.06+1.e7*(t-1e-13))/.0006),
          rtol=1e-11)
free["trajectory"]["times_s"][-1] = 1.2e-13
out = s.solve(**free)
assert out["status"] == "not_caught_by_end" and "readout" not in out
assert out["pulses"][0]["arrival_s"] == [[None]*9]
free["trajectory"] = dict(times_s=[0., 5e-13, 2e-12], offset_mm=[[0]*3, [0]*3, [1., 0, 0]])
out = s.solve(**free)
assert out["status"] == "unresolved_crossing" and "readout" not in out
# Preserve tilted full-grid gain excess, no passive rescaling.
job["project"]["observations"][0]["aperture"] = None
out = s.solve(**job)
assert out["status"] == "unresolved_gain" and "readout" not in out
print(out["status"], [p["budget"]["detector_deficit_J"] for p in out["pulses"]])
conflict = deepcopy(original)
conflict["project"]["components"][3]["pose"]["position_mm"][0] = .018
out = s.solve(**conflict)
assert out["status"] == "unresolved_mask_order" and "readout" not in out
# A heated dump leaves the grid on pass two. The other still sees both legs.
bypass = deepcopy(original)
bypass["mounts"]["X"]["mm_K"][1] = .1
out = s.solve(**bypass)
assert {e["surface"] for e in out["pulses"][1]["events"]} == {"Y/dump", "B/face"}
