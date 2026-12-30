"""Independent flux differences for nonuniform, perturbed 13AC columns."""
from cmath import sin, cos
from itertools import product
from math import pi
from flint import arb
from os_photonics.guided_illuminated import recovery


def absorbed(profile, depth, offset):
    e, h = 1., 1.52
    losses = []
    for t, error in zip(profile, offset):
        index = 2.1+.08j+(-.003+.004j)*t+error
        phase = index*2*pi*101*depth/(532*len(profile))
        c, s = cos(phase), -1j*sin(phase)
        flux = (e*h.conjugate()).real
        e, h = c*e+s*h/index, c*h+s*index*e
        losses.append((e*h.conjugate()).real-flux)
    return [a/abs((e+h)/2)**2 for a in losses]


def run():
    for n in (64, 256):
        args = dict(segments=n, initial_mK=1000, peak_mW=300, rate_per_s=10000)
        row = recovery(**args)
        assert row["status"] == "decay" and row["multiplier"] is not None
        fast = recovery(**dict(args, rate_per_s=20000))
        assert fast["in_box"] and not fast["conditional_decay"] and fast["multiplier"] is None
        high = recovery(**dict(args, initial_mK=5000, peak_mW=400, rate_per_s=1000))
        assert high["conditional_decay"] and not high["in_box"] and high["multiplier"] is None
        heat = float(arb(row["heat_K_W"]))
        feedback = float(arb(row["feedback_per_W"]))
        for depth, sign, step in product((.995, 1., 1.005), (-1, 1), (.01, 1., 10.)):
            offset = [sign*1e-4*((-1)**i+1j*(-1)**(i//3)) for i in range(n)]
            profile = [20*(i % 17)/16 for i in range(n)]
            other = [t+step if t <= 10 else t-step for t in profile]
            a, b = [absorbed(p, depth, offset) for p in (profile, other)]
            resistance = [(110+(101/15)*depth*(i+1)/n)/.995 for i in range(n)]
            assert min(a+b) >= 0
            for values in (a, b):
                assert sum(x*r for x, r in zip(values, resistance)) <= heat+1e-10
            diff = sum(abs(x-y)*r for x, y, r in zip(a, b, resistance))/step
            assert diff <= feedback+1e-10

    for invalid in (dict(peak_mW=-1), dict(initial_mK=20001), dict(bits=63),
                    dict(rate_per_s=False), dict(segments=0)):
        try:
            recovery(**dict(args, **invalid))
        except ValueError:
            continue
        raise AssertionError(invalid)


if __name__ == "__main__":
    run()
