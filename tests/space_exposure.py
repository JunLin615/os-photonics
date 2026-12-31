"""Synthetic native beam dump, thermal registration and a three-pixel line."""
from copy import deepcopy
import json
import numpy as np

from os_photonics import space_exposure as s, space_motion
from os_photonics.space_paths import C

j = s.example()
r = s.solve(**j)
assert r["status"] == "solved"
assert r["intervals"] == [[0, 0], [0, 1], [0, 2], [1, 0]]
dt = .05/C
hit = .012/C
b = r["budget"]
# Uniform illumination clips one of three cells only during the first pulse.
# No heat can reach the dump before its flight time.
check = np.testing.assert_allclose
check(b["source_J"], 2*dt)
check(b["absorbed_J"], dt/3)
check(r["thermal"]["stored_J"], [dt/3])
check(sum(g["energy_J"] for g in r["gates"]), b["read_J"])
check([b["residual_J"], b["flight_check_J"], b["in_flight_J"]], 0., atol=1e-26)
check(r["thermal"]["residual_J"], 0., atol=1e-26)
for row in r["history"]:
    a, z = row["start_s"], row["end_s"]
    expected = max(0., min(z, dt+hit)-max(a, hit))/3
    check(row["carriers"][0]["mask_W"]["0"]["X/dump"]*(z-a), expected, atol=1e-27)
    check(row["end_K"], [300+min(max(z-hit, 0.), dt)/3e-13])
for item in r["geometry"]:
    path = item["paths"][0][0]
    check(path["position_mm"]["X"][1], .0006*min(max(item["start_s"]-hit, 0.), dt)/3e-13)
    # Plane tilted by arctan(.1), basis axis x_local dot ray = -sin(tilt).
    row = path["sweep"]["arrivals"][0]["columns"][0]
    times = (.060-.0006*np.arange(-1, 2)*.1/np.hypot(1., .1))/C
    check(row["pixel_delay_s"][0], times, rtol=1e-14)
# Arrival of launch 2 at three separate pixels. A uniform input stays
# spatially uniform in magnitude apart from the projected area factor.
for i, delay in enumerate(times):
    received = [x for x in r["flights"] if x["frame"] == 2 and np.linalg.norm(x["field"][i])]
    check(received[0]["arrival_s"][0], 2*dt+delay, rtol=1e-14)
    amp = np.array(received[0]["field"][i])@[1, 1j]
    check(amp, np.exp(2j*np.pi*C*delay/.0006)/np.sqrt(3*np.hypot(1., .1)), atol=1e-12)
paused = s.solve(**j, stop_at=1)
check(paused["budget"]["in_flight_J"], dt)
assert s.solve(**j, resume=json.loads(json.dumps(paused["checkpoint"]))) == r
fixed = deepcopy(j)
fixed["motion_mm_K"][0][1][0] = 0.
check(s.solve(**fixed)["budget"]["absorbed_J"], 2*dt/3)
print("absorbed, three gates, in flight at pause", b["absorbed_J"],
      [g["energy_J"] for g in r["gates"]], paused["budget"]["in_flight_J"])
bad = space_motion.example()
bad["frames"][1]["offset_mm"][0][0] = -.001
out = s.solve(**bad)
assert out["status"] == "unresolved_overlap" and "gates" not in out
assert out["squared_gain_bound"] > 1.99
# Coherent excitation of two orthogonal launch modes can evade one mask
# pixel. Independent column powers would instead predict 50% absorption.
pair = deepcopy(j)
carrier = pair["carriers"][0]
path = carrier["paths"][0]
modes = np.zeros((2, 1, 3, 2), complex)
modes[:, 0, :, 0] = np.array([[1, 1, 0], [1, -1, 0]])/np.sqrt(2)
# Back-propagate the desired mask-plane patterns through vacuum.
freq = np.fft.fftfreq(3, .0006)
phase = np.exp(-2j*np.pi*.012*np.sqrt(.0006**-2-freq**2))
u = modes[:, 0, :, 0]
u[:] = np.fft.ifft(np.fft.fft(u)*phase)
path["channel"]["launch"] = s._pairs(modes)
path["emit"].append("b")
carrier["sources"].append("in2")
node = carrier["interfaces"][0]
node["inputs"].append("in2")
node["outputs"].append("b")
node["matrix"] = [s._pairs(np.eye(5))]*2
for shot in pair["frames"][0]["emissions"]+[pair["frames"][1]]:
    value = shot["source"][0][0][0]
    shot["source"] = [s._pairs(np.full(2, value/np.sqrt(2)))]
out = s.solve(**pair)
assert out["status"] == "solved", out["status"]
check(out["budget"]["absorbed_J"], 0., atol=1e-40)
# Original contiguous bright intervals: one ulp changes the nominal delay
# when the mask disappears. Keep the strict overlap test and ledger.
adjacent = deepcopy(j)
adjacent["frames"][0]["emissions"][1]["source"] = [[[1., 0.]]]
out = s.solve(**adjacent)
print("adjacent exposure", out["status"], out["through_s"])
assert out["status"] in {"solved", "unresolved_overlap", "unresolved_clock"}
assert abs(out["budget"]["residual_J"]) < 1e-26
if out["status"] != "solved":
    assert "gates" not in out
