"""Independent calibration, ambiguous and inconsistent dose schedules."""
from flint import ctx
from os_photonics.line_gate_dose import orders

with ctx.workprec(224):
    blocks = [[[2000, 0, 2000, 0]], [[10000, 10000, 10000, 10000]]]
    assert orders(blocks, [1000, 10000], .0005) == [(0, 1)]
    assert orders(blocks, [10000, 1000], .0005) == [(1, 0)]
    assert len(orders(blocks, [1000, 1000], .0005)) == 2
    assert not orders(blocks, [10000, 10000], .0005)
    for bad in ([[[True]*4]]*2, [[[1]*3]]*2, [[], []], blocks[:1]):
        try:
            orders(bad, [10, 10], .0005)
        except ValueError:
            continue
        raise AssertionError(bad)
