"""Retarded shutter and heated plate checks on synthetic native projects."""
from copy import deepcopy
import json

import numpy as np

from os_photonics import space_sweep as s
from os_photonics.space_paths import C

j = s.example()
r = s.solve(**j)
assert r["status"] == "solved", r["status"]
first, second = [g["paths"][0][0]["sweep"] for g in r["geometry"][:2]]
stop, = first["terminals"]
assert stop["reason"] == "opaque_mask" and not first["arrivals"]
np.testing.assert_allclose(stop["time_s"], .013/C, atol=0, rtol=1e-13)
assert len(second["arrivals"]) == 2
for frame in r["geometry"][1:]:
    start = frame["start_s"]
    shift = (frame["held_K"][1]-300)*2e-5
    for n, row in enumerate(frame["paths"][0][0]["sweep"]["arrivals"]):
        # Plane x=.06+shift+vt, with .012 mm and .036 mm glass travel.
        length = .066+.036*n+shift
        arrival = (C*start+length)/(C-3e6)
        np.testing.assert_allclose(row["time_s"], arrival, rtol=2e-14, atol=0)
        transit = [start+x/C for x in np.arange(2+2*n)*.018+.024]
        np.testing.assert_allclose([p["time_s"] for p in row["columns"][0]["path"]],
                                   transit+[arrival], rtol=3e-14, atol=0)
        gain = .96*.04**n*np.exp(2j*np.pi*(length+3e6*arrival)/.0006)
        np.testing.assert_allclose(np.array(row["matrix"][0][0])@[1, 1j], gain, atol=1e-12)
assert shift > 0
assert r["budget"]["in_flight_J"] > 0
assert abs(r["budget"]["residual_J"]) < 1e-26
assert abs(r["budget"]["flight_check_J"]) < 1e-26
assert max(abs(v) for v in r["thermal"]["residual_J"]) < 1e-25
assert abs(r["budget"]["read_J"]-r["gates"][0]["energy_J"]) < 1e-26
paused = s.solve(**j, stop_at=2)
assert s.solve(**j, resume=json.loads(json.dumps(paused["checkpoint"]))) == r
print("native shutter, plate, hot detector", r["budget"])

# Move across a five-pixel mode. Only one pixel is lost even though the
# shutter moves onto the chief between launch and arrival.
partial = deepcopy(j)
channel = partial["carriers"][0]["paths"][0]["channel"]
u = np.zeros((1, 1, 5, 2))
u[..., 0] = 1/np.sqrt(5)
channel.update(launch=s._pairs(u), collect=s._pairs(u))
o = s.solve(**partial, stop_at=1)
direct = o["geometry"][0]["paths"][0][0]["sweep"]["arrivals"][0]
mask = direct["columns"][0]["path"][0]
assert mask["masked_pixels"] == 1
np.testing.assert_allclose(mask["clipped_W"], .2)
np.testing.assert_allclose(np.linalg.norm(direct["matrix"]), .96*.8)

# A contracting unattenuated forward leg cannot certify mixed arrivals.
bad = s.space_motion.example()
bad["frames"][1]["offset_mm"][0][0] = -.001
overlap = s.solve(**bad)
assert overlap["status"] == "unresolved_overlap" and "gates" not in overlap
assert overlap["squared_gain_bound"] > 1.99
print("unresolved overlap", overlap["squared_gain_bound"])

# Keep the original clock guard. Nearby return lengths can cut a slice
# thinner than one representable time increment after a delay is added.
clock = deepcopy(j)
for length in (.06, .087):
    channel = clock["carriers"][0]["paths"][1]["channel"]
    channel["project"]["observations"][0]["pose"]["position_mm"][0] = length
    out = s.solve(**clock)
    print("clock boundary", length, out["status"], out["through_s"])
    assert out["status"] in {"solved", "unresolved_clock"}
    assert abs(out["budget"]["residual_J"]) < 1e-26
