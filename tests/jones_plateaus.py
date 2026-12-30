"""Known finite exposure averages with repeated and collinear directions."""
from os_photonics.jones_affine import solve


def check(observations):
    row = dict(quantity="net_W", values=[12, 13, 8, 7], errors=[0]*4,
               observations=observations)
    return solve(source="synthetic nonuniform gate", channels=[row], depth=16)


assert check([[[0, 0], 10, 0]])["status"] == "compatible"
assert check([[[0, 0], 11, 0]])["status"] == "incompatible"
assert check([[0, 12, 0], [[1, 0], 13, 0]])["status"] == "incompatible"
a = [[[-.5, 0], 9, 0], [[.5, 0], 11, 0]]
assert check(a+[[[0, 0], 10.1, 0]])["status"] == "incompatible"
assert check(a+[[[0, 0], 10, 0]])["status"] == "compatible"
assert check([[[.75, .25], 12.25, 0], [[.25, .75], 12.75, 0]])["cosine"] == "1"
for bad in ([1, .1], [0, float("nan")], True, -1):
    try:
        check([[bad, 10, 0]])
    except ValueError:
        continue
    raise AssertionError(bad)
