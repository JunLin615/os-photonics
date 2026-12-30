"""Probe gain, arm amplitudes and mean coherence together. #1110 comment 8235861432."""
from fractions import Fraction
import json
import sys
from os_photonics.jones_probe import gain_predictions
from jones_amplitudes import setup, reference, MEAN, RADIUS, KEYS, SHIFT
from jones_gain import disturbed

HALF = 1/32


def trial(row, data):
    probes, held, samples = data
    for key, tol in zip(KEYS, SHIFT):
        for bias in (-.068, .068):
            args = disturbed(row, key, held, probes, .07, bias)
            args.update(gains=[(.999, 1.001)]*16, anchor_gains=[(.999, 1.001)]*len(args["anchors"]),
                        gain_offset=(-.069, .069), coherence=(MEAN.real, MEAN.imag))
            box = dict(coherence_radius=RADIUS, arm_amplitudes=[(1-HALF, 1+HALF)]*2)
            for method, extra in (("joint", box), ("locked", {})):
                pred = gain_predictions(**args, **extra)
                for i, pair in enumerate(pred["predictions"]):
                    refs = samples[HALF, i, key]
                    lo, hi = min(p[2] for p in refs), max(p[3] for p in refs)
                    a, b = map(Fraction, pair)
                    t = Fraction(tol)
                    sign = int(a > t)-int(b < -t)
                    yield dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"],
                               ratio=row["ratio"], scale=row["scale"], bias=bias, quantity=key,
                               method=method, interval=pair, state=i, reference=[lo, hi], sign=sign,
                               covered=a-t <= Fraction(lo) and Fraction(hi) <= b+t,
                               wrong=bool(sign == 1 and lo < -tol or sign == -1 and hi > tol))


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = (setup(r, w)[-1], *reference(r, w))
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
