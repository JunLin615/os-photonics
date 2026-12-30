"""Independent thermal images and limiting cases for surface heat pulses."""
from math import sqrt, exp, erfc, pi, fsum
from flint import arb, ctx
from os_photonics.guided_pulse_admittance import surface


def step(ns):
    if ns == 0:
        return 0.
    root = sqrt(ns/100000)
    # Invert tanh(sqrt(s RC))/sqrt(s RC) by successive rear reflections.
    def image(k):
        return root*exp(-(k/root)**2)/sqrt(pi)-k*erfc(k/root)
    return 200*fsum([image(0)]+[2*(-1)**k*image(k) for k in range(1, 41)])


def run():
    case = dict(resistance_K_W=100, capacity_nJ_K=1000, peak_mW=1000, period_ns=50000)
    with ctx.workprec(192):
        for on in (10, 50, 100):
            for age in (0, 1, 5, 50000-on):
                args = dict(case, on_ns=on, after_ns=age)
                a, b = (arb(surface(**args, bits=bits)["rise_K"]) for bits in (96, 160))
                assert a.overlaps(b)
                assert 2*a.rad() <= arb("1e-6")
                short = arb(surface(**args, modes=16)["rise_K"])
                # Near the next pulse, fewer roundoff terms can give a narrower interval.
                assert short.overlaps(a)
                reference = fsum(step(t+on)-step(t) for t in range(age, age+33*50000, 50000))
                assert abs(float(b)-reference) < 1e-9
                fine = arb(surface(**args, bits=160, modes=1024)["rise_K"])
                assert b.overlaps(fine) and abs(float(fine)-reference) < 1e-9
    for on, expected in ((0, 0), (50000, 100)):
        assert arb(surface(**case, on_ns=on, after_ns=0)["rise_K"]) == expected
    for bad in (dict(on_ns=50001), dict(after_ns=-1), dict(bits=63), dict(peak_mW=True)):
        try:
            surface(**dict(args, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
