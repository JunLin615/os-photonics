"""Specific state predictions from the finite shutter study. #1110 comment 8235094125."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.jones_probe import segmented
from jones_probe import setup, KEYS, SHIFT


def trial(row, data):
    _, inputs, responses, _ = data
    for key, tol in zip(KEYS, SHIFT):
        info = row["checks"][key]
        anchors = [(t, y, Fraction(e)) for t, y, e in info["anchors"]]
        result = segmented(squared_norm=2, times_s=row["times_s"][:16], anchors=anchors,
                           power_ratio=row["ratio"], readings=info["readings"],
                           errors=list(map(Fraction, info["errors"])), curvature=2*info["error"],
                           inputs=inputs)
        if result["operator_error"] != row["table"]["operator_error"][key]:
            raise ArithmeticError("replay budget changed")
        for i, v in enumerate(inputs):
            ref = responses[i][key]
            for name, estimate in (("specific", result["predictions"][i]),
                                   ("matrix", dict(value=np.vdot(v, result["matrix"]@v).real,
                                                   error=2*result["operator_error"]))):
                value, error = estimate["value"], estimate["error"]
                yield dict(radius_nm=row["table"]["radius_nm"], segments=row["segments"],
                           fixed=row["fixed"], ratio=row["ratio"], scale=row["scale"],
                           state=i, quantity=key, method=name, value=value, error=error, reference=ref,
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
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
