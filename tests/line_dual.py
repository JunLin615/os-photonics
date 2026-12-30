"""Unmeasured signed moments for point masses, zero and two-atom extrema."""
from flint import ctx, arb
from os_photonics.line_monitor import implied_sides


def check(points):
    def mean(k, signed):
        return sum(p*t**k*((t > 0)-(t < 0) if signed else 1) for t, p in points)
    values = dict(zip(("normalized_mean", "second", "third"),
                      ([mean(k, False)]*2 for k in (1, 2, 3))))
    bounds = implied_sides(values)
    for k, (lo, hi) in enumerate(bounds.values()):
        assert lo <= mean(k, True) <= hi
    return bounds


with ctx.workprec(224):
    for i in range(-128, 129):
        check([(i/128, 1)])
        check([(i/128, .25), (0., .25), (-.25, .5)])
    for s in (-1, 1):
        bounds = check([(s, .25), (-s/4, .75)])
        assert all(hi-lo < 1e-8 for lo, hi in bounds.values())
    assert implied_sides(dict(normalized_mean=[0, 0], second=[0, 0], third=[.5, .5])) is None
