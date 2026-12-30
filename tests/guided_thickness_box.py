"""Physical depth box and its narrow-limit absorption."""
from flint import arb, ctx
from os_photonics.guided_optical_phase import thickness_factor
from os_photonics.guided_ramp_arb import _lower


def run():
    args = dict(refine=True, coupled=True, local=[arb(10)]*64, phase=True, index_micro=(100, 100))
    nominal = _lower(arb(10), 64, **args)
    assert nominal == _lower(arb(10), 64, **args, thickness_ppm=0)
    for ppm in (1000, 2500, 5000):
        scale = thickness_factor(ppm)
        assert all(scale.contains(arb(10**6+s*ppm)/10**6) for s in (-1, 1))
        values = _lower(arb(10), 64, **args, thickness_ppm=ppm)
        assert all(0 < a <= b for a, b in zip(values, nominal))
    for ppm in (True, -1, 10**6):
        try:
            thickness_factor(ppm)
        except ValueError:
            continue
        raise AssertionError(ppm)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
