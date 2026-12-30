"""Physical and record axes remain distinct in the force matrix."""
from flint import arb, ctx
from os_photonics.line_label_set import edge_range

with ctx.workprec(224):
    costs = [[arb(1), arb(3)], [arb(2), arb(4)]]
    # The only feasible weighted sums are 9 and 7, divided by three.
    hull = edge_range(costs, [1, 2], [[0, 1], [0, 1]])
    assert hull.contains(3) and hull.overlaps(arb(7)/3)
    assert hull > arb("2.33333") and hull < arb("3.00001")
    assert edge_range(costs, [1, 2], [[1], [0, 1]]).overlaps(arb(7)/3)
