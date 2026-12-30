"""Isolate label uncertainty using known individual gate forces. #1110 comment 8236056384."""
from itertools import permutations
from pathlib import Path
import json
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_label_set import conditional_labels, assignment_range
from os_photonics.line_readback import render_force


def study(request):
    rng = np.random.default_rng(61552)
    floor = arb("1e-28")
    weights = [9, 9, 1, 1]

    def mean(row, order):
        return sum(w*row[j] for w, j in zip(weights, order))/20

    for i, pair in enumerate(request):
        basis = prepare(radius_nm="142.08", models=pair["models"],
                        lines=[dict(wavelength_nm=w, irradiance_W_m2=500) for w in ("531.95", "532.05")])
        for offsets in (("0", "0"), (".1", "0"), (".3", "0"), (".6", "0"), ("0", "-.3")):
            for h in (".02", ".2"):
                truth = [[sum(b*(arb(d)+s*arb(h)).cos() for (a, b), d, s in zip(row, offsets, (side, -side)))
                          for side in (-1, -1, 1, 1)] for row in basis]
                expected = [mean(row, range(4)) for row in truth]
                _, target = render_force(expected, floor)
                for tag in (0, 4, 8, 16, 32):
                    means = [16*(2500*(10**6+k*tag)+5) for k in (3, 1, -1, -3)]
                    for draw in range(16):
                        perm = rng.permutation(4).tolist()
                        counts = rng.poisson(means)[perm].tolist()
                        possible = conditional_labels(means, counts, ".001")["possible"]
                        allowed = [p for p in permutations(range(4)) if all(j in r for j, r in zip(p, possible))]
                        retained = all(perm.index(j) in r for j, r in enumerate(possible))
                        stored = [[row[j] for j in perm] for row in truth]
                        values = [assignment_range(row, weights, possible) for row in stored]
                        for row, v in zip(stored, values):
                            direct = [mean(row, p) for p in allowed]
                            reference = min(x.lower() for x in direct).union(max(x.upper() for x in direct))
                            assert v.overlaps(reference)
                            assert abs(v.lower()-reference.lower()) < arb("1e-32")
                            assert abs(v.upper()-reference.upper()) < arb("1e-32")
                        locked = [mean(row, range(4)) for row in stored]
                        for mode, result in (("set", values), ("locked", locked)):
                            text, signs = render_force(result, floor)
                            yield dict(pair=i, delta=offsets, half=h, ppm=tag, draw=draw, perm=perm,
                                       counts=counts, possible=possible, matchings=len(allowed), mode=mode,
                                       retained=retained, signs=signs, force_N=text,
                                       overlap=all(v.overlaps(t) for v, t in zip(result, expected)),
                                       decided=0 not in signs, wrong=0 not in signs and signs != target)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    with ctx.workprec(224):
        for record in study(json.loads(path.read_text())):
            print(json.dumps(record, allow_nan=False))
