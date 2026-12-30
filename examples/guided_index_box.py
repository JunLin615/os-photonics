"""Independent matrix comparisons at index-error corners and alternating profiles."""
from cmath import cos, sin
from itertools import product
import json
from math import pi
from flint import arb, ctx
from os_photonics.guided_ramp_arb import _lower


def reference(indices):
    e, h = 1., 1.52
    b = 2*pi*101/532
    samples = []
    for index in indices:
        phase = index*b/(2*len(indices))
        c, s = cos(phase), -1j*sin(phase)
        fields = [e]
        for _ in range(2):
            e, h = c*e+s*h/index, c*h+s*index*e
            fields.append(e)
        samples.append(min(abs(z)**2 for z in fields)*b*(index**2).imag)
    return [v/abs((e+h)/2)**2 for v in samples]


def check(n, k, box):
    settings = dict(refine=True, coupled=True, local=[arb(k)]*n, phase=True)
    bounds = _lower(arb(k), n, **settings, index_micro=box)
    a, b = box
    indices = [2.1+.08j+(-.003+.004j)*t+(a*x+1j*b*y)*1e-6
               for t, x, y in product((k, 20), (-1, 1), (-1, 1))]
    profiles = [[index]*n for index in indices]
    profiles.append([indices[(j*5)%8] for j in range(n)])
    gap = min(v-float(m) for p in profiles for v, m in zip(reference(p), bounds))
    return dict(cells=n, minimum_K=k, index_micro=box, profiles=len(profiles),
                minimum_gap=gap, integral=float(sum(bounds)/n))


if __name__ == "__main__":
    held = [(750, 750), (1000, 100)]
    for bits, boxes in ((96, [(k, k) for k in (0, 100, 500, 1000)]+held), (160, held)):
        with ctx.workprec(bits):
            for n, k, box in product((64, 256), (0, 10, 18), boxes):
                row = check(n, k, box)
                print(json.dumps(dict(bits=bits, **row)))
                if row["minimum_gap"] < -1e-11:
                    raise AssertionError(row)
