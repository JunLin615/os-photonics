"""Multiple delays with one power distribution. #7 registration 8231788117."""
import json
import sys
import numpy as np
from heat_wings import boxes, entries, audit, L, MODES
from heat_transfer_readout import detectors
from os_photonics.cooling_receiver import response

DELAYS = (.004, .012, .032)


def cases(record):
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)

        def matrices(delay, order):
            if not delay:
                return detectors(record["target"], j == 6, order*2)
            out = response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                           time_s=delay*1e6*L*L, sources_m=src, receivers_m=regions[:4],
                           order=order)
            return out["response_K_W"], out["tail_K_W"]

        data = {t: (*matrices(t, 32), *matrices(t, 40)) for t in (0., *DELAYS)}
        for times in [(t,) for t in data]+[DELAYS, (0., *DELAYS)]:
            rows = [np.vstack([data[t][i] for t in times]) for i in range(4)]
            for budget in (1e-14, 1e-12, 1e-10, 1e-8):
                for k, p in enumerate(pair):
                    yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                               n=record["n"], mode=MODES[j+5], endpoint=k, theta=times, budget_K=budget,
                               **audit(record, train, mode, p, *rows, budget))


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
