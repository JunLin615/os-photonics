"""Check continuous-film absorption floors against an independent matrix propagation."""
from cmath import sin, cos
from math import pi
import json
from flint import arb, ctx
from os_photonics.guided_ramp_arb import _lower


def sample(profile):
    # Propagate E and H from a unit outgoing substrate wave to vacuum.
    b = 2*pi*101/532
    e, h = 1., 1.52
    rows = []
    for t in profile:
        index = 2.1+.08j+(-.003+.004j)*t
        phase = b*index/(2*len(profile))
        c, s = cos(phase), -1j*sin(phase)
        points = [e]
        for _ in range(2):
            e, h = c*e+s*h/index, c*h+s*index*e
            points.append(e)
        rows.append(b*(index**2).imag*min(abs(x)**2 for x in points))
    return [v/abs((e+h)/2)**2 for v in rows]


def cases():
    for n in (64, 256):
        for k in (0, 10, 18):
            for name in ("low", "high", "stair", "held"):
                floors = [k]*n
                if name == "held":
                    floors = [k+(20-k)*j//(2*n) for j in range(n)]
                profiles = dict(low=floors, high=[20]*n,
                                stair=[k if j<n//2 else 20 for j in range(n)],
                                held=[v if (j*37)%11 < 5 else 20 for j, v in enumerate(floors)])
                settings = dict(refine=True, coupled=True, local=list(map(arb, floors)))
                old = _lower(arb(k), n, **settings)
                new = _lower(arb(k), n, phase=True, **settings)
                truth = sample(profiles[name])
                gap = min(y-float(a) for y, a in zip(truth, new))
                yield dict(cells=n, minimum_K=k, case=name, minimum_gap=gap,
                           stronger=sum(a > b for a, b in zip(new, old)),
                           loss=max(float(b-a) for a, b in zip(new, old)),
                           gain=float(sum(new)-sum(old))/n)


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for row in cases():
                print(json.dumps(dict(bits=bits, **row)))
                if row["minimum_gap"] < -1e-11 or row["loss"] > 1e-11:
                    raise AssertionError(row)
