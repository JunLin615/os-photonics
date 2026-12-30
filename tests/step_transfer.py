from math import log
from os_photonics.step_transfer import solve

target = dict(readings_K=[0, 2, 3], errors_K=[0]*3, interval_s=1)
pilot = dict(target, lifetime_s=[2, 3])
flat = dict(target, readings_K=[0]*3)
assert solve(target=target, references=[])["lifetime_s"] == [0, None]
assert solve(target=flat, references=[pilot])["lifetime_s"] == [0, None]
assert solve(target=target, references=[dict(pilot, **flat)])["clock_scale"] == [0, None]
result = solve(target=target, references=[pilot, dict(pilot, lifetime_s=[1, 2.5])])
assert max(abs(v-w) for v, w in zip(result["lifetime_s"], [2, 2.5])) < 1e-14
assert abs(result["clock_scale"][0]-2*log(2)) < 1e-14
assert solve(target=target, references=[pilot, dict(pilot, lifetime_s=[4, 5])])["status"] == "incompatible"
assert solve(target=target, references=[dict(pilot, readings_K=[0, 1, 0])])["status"] == "incompatible"
try:
    solve(target=dict(target, clock_radius=.01), references=[])
except ValueError:
    pass
else:
    raise AssertionError
