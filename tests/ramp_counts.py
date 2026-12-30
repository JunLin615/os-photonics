from math import log, sqrt
from os_photonics.ramp_counts import interval, allocate

assert allocate(weights=[-2, 1, 0], total=12) == [7, 4, 1]
args = dict(weights=[.5, .5], counts=[[75, 25], [25, 75]], risk=.01, remainder=0.)
r = interval(**args, bias_modes=[[.1, -.1]])
assert r["center"] == r["drift"] == 0 and abs(r["noise"]-sqrt(log(200)/100)) < 1e-14
assert interval(**args, bias_modes=[[.1, 0], [0, -.1]])["drift"] == .1
assert interval(**dict(args, counts=[[0, 0], [0, 1]]), bias_modes=[])["bounds"] is None
