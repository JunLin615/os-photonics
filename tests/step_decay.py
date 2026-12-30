from os_photonics.step_decay import solve
from math import log


def check(y, e=(0, 0, 0), **kw):
    return solve(readings_K=y, errors_K=e, interval_s=2, **kw)


for y in ([0, 2, 3], [12, 8, 6]):
    row = check(y)
    assert row["decay_fraction"] == ["1/2", "1/2"]
    assert row["lifetime_s"] is None
    assert abs(row["nominal_s"][0]-2/log(2)) < 1e-14
assert check([3]*3, clock_radius=0)["lifetime_s"] == [0, None]
for y in ([1, 2, 1], [0, 0, 1], [0, 1, 1], [0, 1, 2]):
    assert check(y)["status"] == "incompatible"
assert check([0, 2, 3], [0, .25, 0])["decay_fraction"] == ["1/3", "5/7"]
for y, e, clock in [([1]*3, [0]*3, 1), ([True]*3, [0]*3, 0),
                    ([1]*3, [-1]*3, 0), ([1]*2, [0]*3, 0)]:
    try:
        check(y, e, clock_radius=clock)
    except ValueError:
        continue
    raise AssertionError
