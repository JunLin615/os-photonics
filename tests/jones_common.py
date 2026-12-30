"""Shared phase, disjoint arcs, exact endpoints and nondyadic tangency."""
from fractions import Fraction
from os_photonics.jones_common import solve
from os_photonics.utilities import guide

q = guide("jones_common")["example"]
out = solve(**q)
assert out["status"] == "compatible"
x, y = Fraction(out["cosine"]), Fraction(out["sine"])
assert x*x+y*y == 1 and abs(x-.6) < .002 and abs(y-.8) < .0002
a, b = q["channels"]
q["channels"] = [a, dict(b, reading=0)]
assert solve(**q)["status"] == "incompatible"
for row in q["channels"]:
    assert solve(**dict(q, channels=[row]))["status"] == "compatible"


def exact(reading, **settings):
    row = dict(a, values=[3, 0, -3, 0], errors=[0]*4, reading=reading, error=0)
    return solve(**dict(q, channels=[row], **settings))


assert exact(1)["status"] == "unresolved"
assert exact(-3)["cosine"] == "-1"
assert exact(0)["cosine"] == "0"
assert exact(4)["status"] == "incompatible"
assert exact(-3, max_boxes=1)["status"] == "unresolved"
assert solve(**dict(q, channels=[dict(a, values=[1, 2, 3, 4])]))["status"] == "incompatible"
for bad in ([a, a], [dict(a, error=-1)], [dict(a, parity="even")]):
    try:
        solve(**dict(q, channels=bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# All quadrants with exact dyadic chart parameters. A 3-4-5 triangle
# and these integer observations require no input rounding.
for sx in (-1, 1):
    for sy in (-1, 1):
        force = dict(a, values=[5, 0, -5, 0], errors=[0]*4, reading=sx*3, error=0)
        torque = dict(b, values=[0, 5, 0, -5], errors=[0]*4, reading=sy*4, error=0)
        result = solve(**dict(q, channels=[force, torque]))
        assert Fraction(result["cosine"]) == Fraction(sx*3, 5)
        assert Fraction(result["sine"]) == Fraction(sy*4, 5)
