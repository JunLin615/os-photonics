"""Refit thermal certificates over drift vertices. #7 8231961857."""
from fractions import Fraction
from itertools import product
import json
import sys
import numpy as np
from heat_clock import boxes, entries, L, MODES, DELAYS, response, q
from os_photonics.readout_sign import table
from os_photonics.source_hull import separate


def expand(problem, slope, second, tail, radius):
    start = len(problem["bands"])-len(slope)-1
    a = np.array(problem["matrix"])
    b = np.array(problem["bands"])
    ends = np.stack((a.copy(), a.copy()))
    for i, (d, h, e) in enumerate(zip(slope, second, tail), start):
        # Absorb rounding of the affine vertices into the detector bands.
        loss = Fraction(0)
        for row, sign in zip(ends, (-1, 1)):
            for j, v in enumerate(d):
                exact = q(a[i, j])+sign*q(radius)*q(v)
                row[i, j] = float(exact)
                loss = max(loss, abs(q(row[i, j])-exact))
        margin = loss+q(radius)**2*q(max(h))+q(max(e))+q(1e-18)
        b[i] = [np.nextafter(float(q(b[i, 0])-margin), -np.inf),
                np.nextafter(float(q(b[i, 1])+margin), np.inf)]
    return ends, b, start


def cases(record):
    total = record["total_W"]
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)
        data = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                         sources_m=src, receivers_m=regions[:4], time_s=t*1e6*L*L,
                         order=32, clock_radius=.001) for t in DELAYS]

        def join(key):
            return total*np.vstack([r[key] for r in data])

        a, e = join("response_K_W"), join("tail_K_W")
        slope, second, tail = [join("clock_"+k+"_K_W") for k in ("slope", "quadratic", "tail")]
        for k, center in enumerate(pair):
            problem = table(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                            base=np.array(record["target"]["deposited_W"])/total,
                            limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                            transfer_K=a, tails_K=e, reference=center/total, budget_K=1e-12,
                            signed_projection_K=np.sign(mode@center)*mode*total, weak_K=1e-12)
            for radius in (1e-4, 1e-3):
                ends, bands, start = expand(problem, slope, second, tail, radius)
                for shared in (True, False):
                    vertices = []
                    for signs in product((0, 1), repeat=1 if shared else len(DELAYS)):
                        idx = np.zeros(len(bands), int)
                        idx[start:-1] = np.repeat(signs, 4*len(DELAYS)//len(signs))
                        vertices.append(ends[idx, np.arange(len(bands))])
                    cert = separate(vertices=vertices, bands=bands,
                                    base=problem["base"], limit=problem["limit"])
                    yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                               n=record["n"], mode=MODES[j+5], endpoint=k, radius=radius,
                               shared=shared, certificate=cert)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False), flush=True)
