"""Check nominal reduction, independent clocks and initial-profile inflation."""
from flint import arb, ctx
from os_photonics.guided_tail_modes import tail, WEIGHTS
from os_photonics.guided_layer_tail import layer_modes, layer_tail


def run():
    for us in (1, 10, 100):
        t = arb(us)/10**6
        assert abs(layer_tail(t, 0)-tail(t)) < arb("1e-23")
        for ppm in (5000, 7500, 10000):
            e = arb(ppm)/10**6
            assert layer_tail(t, ppm) > tail(t*(1-e)/(1+e))
            assert layer_modes(ctx.prec, ppm)[0][1] > arb(WEIGHTS[0])/10**8
    for t, ppm in [(-1, 0), (0, True), (1, 10**6)]:
        try:
            layer_tail(t, ppm)
        except ValueError:
            continue
        raise AssertionError((t, ppm))


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
