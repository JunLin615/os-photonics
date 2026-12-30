"""Joint uncertainty in phase coherence and two arm amplitudes. #1110 comment 8235469375."""
from itertools import product
import json
import sys
import numpy as np
from jones_disk import setup, KEYS, SHIFT, settings, segmented

MEAN = .5-.25j
RADIUS = 1/1024
HALF = (1/1024, 1/32)


def reference(r, w):
    held, read = setup(r, w, reader=True)
    samples = {}
    for half in HALF:
        for i, v in enumerate(held):
            for x, y in product((1-half, 1, 1+half), repeat=2):
                quad = [read(np.r_[x*v[:2], phase*y*v[2:]]) for phase in (1, -1, 1j, -1j)]
                for key in KEYS:
                    a, b, c, d = [p[key] for p in quad]
                    slope = complex(a-b, c-d)/2
                    mid = (a+b)/2+(slope.conjugate()*MEAN).real
                    delta = RADIUS*abs(slope)
                    samples.setdefault((half, i, key), []).append([x, y, mid-delta, mid+delta])
    return held, samples


def trial(row, data):
    inputs, samples = data
    for key, tol in zip(KEYS, SHIFT):
        args = settings(row, key, inputs)
        args.update(coherence=(MEAN.real, MEAN.imag), coherence_radius=RADIUS)
        nominal = segmented(**args)
        for half in HALF:
            box = [(1-half, 1+half)]*2
            full = segmented(**args, arm_amplitudes=box)
            for method, result in (("box", full), ("locked", nominal)):
                for i, estimate in enumerate(result["predictions"]):
                    refs = samples[half, i, key]
                    lo, hi = min(p[2] for p in refs), max(p[3] for p in refs)
                    value, error = estimate["value"], estimate["error"]
                    sign = int(value > error+tol)-int(value < -error-tol)
                    yield dict(radius_nm=row["table"]["radius_nm"], segments=row["segments"],
                               fixed=row["fixed"], ratio=row["ratio"], scale=row["scale"],
                               half=half, state=i, quantity=key, method=method,
                               value=value, error=error, reference=refs,
                               covered=bool(value-error-tol <= lo and hi <= value+error+tol),
                               sign=sign, wrong=bool(sign == 1 and lo < -tol or
                                                     sign == -1 and hi > tol))


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = reference(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
