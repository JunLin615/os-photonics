"""Shared complementary weights, constant gates and budget exhaustion."""
from os_photonics.jones_affine import solve

constant = dict(quantity="net_W", values=[7]*4, errors=[0]*4,
                observations=[[0, 7, 0], [1, 7, 0]])
varying = dict(quantity="other_W", values=[4, 2, 0, 2], errors=[0]*4,
               observations=[[0, 3.5, 0], [1, 2.5, 0]])


def fit(*rows, **limits):
    return solve(source="synthetic", channels=rows, depth=16, plateau_weight=.5, **limits)


assert fit(constant)["status"] == "compatible"
assert fit(dict(constant, observations=[[0, 7.1, 0]]), weight_radius=.5)["status"] == "incompatible"
assert fit(varying)["status"] == "incompatible"
assert fit(varying, weight_radius=.5, weight_depth=0)["status"] == "unresolved"
out = fit(varying, constant, weight_radius=.5)
assert out["status"] == "compatible" and out["weight"] in ("1/4", "3/4")
for bad in (-.01, 1):
    try:
        fit(constant, weight_radius=bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)

assert fit(varying, weight_radius=.5, weight_pilot=[.75, 0])["weight"] == "3/4"
assert fit(varying, weight_radius=.5, weight_pilot=[.5, .125])["status"] == "incompatible"
assert fit(constant, weight_radius=.125, weight_pilot=[.75, .125])["weight"] == "5/8"
assert fit(constant, weight_pilot=[.75, .125])["reason"] == "weight_pilot"
for bad in ([0], [.5, -.1], [True, .1], [0, float("inf")]):
    try:
        fit(constant, weight_pilot=bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)
