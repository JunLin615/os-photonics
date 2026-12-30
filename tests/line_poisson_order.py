"""Finite independent Poisson sums with explicit omitted mass."""
from flint import arb, ctx
from os_photonics.line_label_risk import poisson_order


def direct(x, y):
    a, b = (-x).exp(), (-y).exp()
    below = value = arb(0)
    for j in range(1, 2001):
        value += b*(below+a/2)
        below += a
        a, b = a*x/j, b*y/j
    # For larger Y the missing contribution is at most its whole tail.
    return value+arb(0, b/(1-y/2001))


with ctx.workprec(224):
    for a, b in ((120, 80), (1000, 990), (60, 1)):
        x, y = arb(a), arb(b)
        reference = direct(x, y)
        estimate = poisson_order(x, y)
        assert estimate.contains(reference)
        assert estimate > 0 and estimate < arb(".5")
