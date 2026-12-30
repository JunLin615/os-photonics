"""Test start and midpoint sampling against integrated exposures. #7 8232022158."""
import json
import sys
import numpy as np
from heat_wings import boxes, entries, audit, L, MODES
from heat_cooling import DELAYS, response


def cases(record):
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)

        def matrices(duration=0., shift=0., order=32):
            values = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                               sources_m=src, receivers_m=regions[:4], order=order,
                               time_s=(t+shift)*1e6*L*L, duration_s=duration*1e6*L*L)
                      for t in DELAYS]
            return tuple(np.vstack([out[key] for out in values])
                         for key in ("response_K_W", "tail_K_W"))

        start = matrices()
        for duration in (.001, .008, .024):
            a, e = matrices(duration)
            fine, tail = matrices(duration, order=40)
            mid = matrices(shift=duration/2)
            for k, p in enumerate(pair):
                def difference(data):
                    b, rem = data
                    return max(abs((a-b)@p)+(e+rem)@p)

                yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                           n=record["n"], mode=MODES[j+5], endpoint=k, duration=duration,
                           start_K=difference(start), midpoint_K=difference(mid),
                           refinement_K=max(abs((a-fine)@p)+(e+tail)@p),
                           **audit(record, train, mode, p, a, e, fine, tail, 1e-12))


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
