"""Dyadic known phases including a silent difference and equal weights."""
from fractions import Fraction
from os_photonics.jones_invariant import screen, cross_screen

for a, b in ((2, -3), (1, 1), (0, 0), (-4, 3)):
    for i in range(17):
        w = i/16
        data = dict(quantity="net_W", values=[7+a, 7+b, 7-a, 7-b], errors=[0]*4,
                    observations=[[0, 7+w*a+(1-w)*b, 0], [1, 7+(1-w)*a+w*b, 0]])
        result = screen(channels=[data], plateau_weight=.5, weight_radius=.5)
        lo, hi = map(Fraction, result["squared_imbalance"])
        assert result["status"] == "unresolved"
        assert lo <= (2*w-1)**2 <= hi
        if a != b:
            assert lo == hi
            status = screen(channels=[data], plateau_weight=.5, weight_radius=0)["status"]
            assert (status == "incompatible") == (w != .5)
bad = dict(data, values=[1, 2, 3, 4])
assert screen(channels=[bad], plateau_weight=.5, weight_radius=0)["status"] == "incompatible"


# Exact phase zero. Exchanging gates in only the second channel
# preserves its squared invariant but changes the required phase.
first = dict(quantity="net_W", values=[9, 7, 5, 7], errors=[0]*4,
             observations=[[0, 8.5, 0], [1, 7.5, 0]])
second = dict(quantity="other_W", values=[1, 5, 1, -3], errors=[0]*4,
              observations=[[1, 4, 0], [0, 2, 0]])
swapped = dict(second, observations=[[0, 4, 0], [1, 2, 0]])
args = dict(plateau_weight=.75, weight_radius=0)
assert cross_screen(channels=[first, second], **args)["status"] == "unresolved"
assert screen(channels=[first, swapped], **args)["status"] == "unresolved"
assert cross_screen(channels=[first, swapped], **args)["status"] == "incompatible"

from os_photonics.jones_invariant import solve
from os_photonics.utilities import guide

request = guide("jones_invariant")["example"]
out = solve(**request)
assert out["status"] == "compatible" and out["search"]["weight"] == "3/4"
obs = request["channels"][1]["observations"]
obs[0][1], obs[1][1] = obs[1][1], obs[0][1]
assert solve(**request)["status"] == "incompatible"
