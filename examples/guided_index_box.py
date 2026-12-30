"""Independent matrix comparisons at index-error corners and alternating profiles."""
from cmath import cos, sin
from itertools import product
import json
from math import pi
from flint import arb, ctx
from os_photonics.guided_ramp_arb import _lower


def reference(indices, thickness_nm=101):
    e, h = 1., 1.52
    b = 2*pi*thickness_nm/532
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


def check(n, k, box, thickness_ppm=0):
    settings = dict(refine=True, coupled=True, local=[arb(k)]*n, phase=True)
    bounds = _lower(arb(k), n, **settings, index_micro=box, thickness_ppm=thickness_ppm)
    a, b = box
    indices = [2.1+.08j+(-.003+.004j)*t+(a*x+1j*b*y)*1e-6
               for t, x, y in product((k, 20), (-1, 1), (-1, 1))]
    profiles = [[index]*n for index in indices]
    profiles.append([indices[(j*5)%8] for j in range(n)])
    offsets = (-1, -.3, 0., .6, 1) if thickness_ppm else (0.,)
    gap = min(v-float(m) for p in profiles for a in offsets
              for v, m in zip(reference(p, 101*(1+a*thickness_ppm/10**6)), bounds))
    return dict(cells=n, minimum_K=k, index_micro=box, profiles=len(profiles)*len(offsets),
                minimum_gap=gap, integral=float(sum(bounds)/n))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--thickness", action="store_true")
    if parser.parse_args().thickness:
        for bits in (96, 160):
            with ctx.workprec(bits):
                for n, k, ppm in product((64, 256), (0, 10, 18), (0, 1000, 5000, 2500)):
                    row = check(n, k, (100, 100), ppm)
                    print(json.dumps(dict(bits=bits, thickness_ppm=ppm, **row)))
                    if row["minimum_gap"] < -1e-11:
                        raise AssertionError(row)
        raise SystemExit
    held = [(750, 750), (1000, 100)]
    for bits, boxes in ((96, [(k, k) for k in (0, 100, 500, 1000)]+held), (160, held)):
        with ctx.workprec(bits):
            for n, k, box in product((64, 256), (0, 10, 18), boxes):
                row = check(n, k, box)
                print(json.dumps(dict(bits=bits, **row)))
                if row["minimum_gap"] < -1e-11:
                    raise AssertionError(row)
