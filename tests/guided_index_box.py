"""Index-law enclosure and the limiting fixed optical calculation."""
from flint import acb, arb, ctx
from os_photonics.guided_optical_phase import index_box
from os_photonics.guided_ramp_arb import _lower


def run():
    settings = dict(local=[arb(10)]*64, coupled=True, refine=True, phase=True)
    fixed = _lower(arb(10), 64, **settings)
    assert fixed == _lower(arb(10), 64, **settings, index_micro=[0, 0])
    for box in ((100, 1000), (1000, 100), (0, 1000)):
        _, _, rectangle = index_box(box)
        assert rectangle.contains(acb(*box)/10**6)
        bounded = _lower(arb(10), 64, **settings, index_micro=box)
        assert all(0 < y <= x for x, y in zip(fixed, bounded))
    for invalid in ((0, 80000), (2040000, 0), (True, 1), (0, -1), (1,)):
        try:
            index_box(invalid)
        except ValueError:
            continue
        raise AssertionError(invalid)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
