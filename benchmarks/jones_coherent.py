"""Partial relative coherence during held acquisition. #1110 comment 8235149123."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.jones_probe import segmented
from jones_probe import setup, KEYS, SHIFT

MEANS = [(0, 0), (Fraction(3, 5), Fraction(4, 5)), (.5, -.25)]


def reference(r, w):
    held, read = setup(r, w, reader=True)
    cases = []
    for mu in MEANS:
        z = complex(*mu)
        phase = z/abs(z) if z else 1
        weight = (1+abs(z))/2
        refs = []
        for v in held:
            a, b = (read(np.r_[v[:2], sign*phase*v[2:]]) for sign in (1, -1))
            refs.append({k: weight*a[k]+(1-weight)*b[k] for k in KEYS})
        cases.append((mu, refs))
    return held, cases


def trial(row, data):
    inputs, cases = data
    for key, tol in zip(KEYS, SHIFT):
        info = row["checks"][key]
        anchors = [(t, y, Fraction(e)) for t, y, e in info["anchors"]]
        args = dict(squared_norm=2, times_s=row["times_s"][:16], anchors=anchors,
                    power_ratio=row["ratio"], readings=info["readings"],
                    errors=list(map(Fraction, info["errors"])), curvature=2*info["error"],
                    inputs=inputs)
        nominal = segmented(**args)["predictions"]
        for mu, refs in cases:
            actual = segmented(**args, coherence=mu)["predictions"]
            for name, estimates in (("known", actual), ("ignored", nominal)):
                for i, estimate in enumerate(estimates):
                    value, error = estimate["value"], estimate["error"]
                    ref = refs[i][key]
                    yield dict(radius_nm=row["table"]["radius_nm"], segments=row["segments"],
                               fixed=row["fixed"], ratio=row["ratio"], scale=row["scale"],
                               mean=list(map(str, mu)), state=i, quantity=key, method=name,
                               value=value, error=error, reference=ref,
                               covered=bool(abs(value-ref) <= error+tol),
                               sign=int(value > error+tol)-int(value < -error-tol))


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["status"] == "overlap":
            print(json.dumps(item))
        elif item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = reference(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
