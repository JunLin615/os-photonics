"""Independent signal gain drift. #1110 comment 8235543349."""
import json
import sys
import numpy as np
from os_photonics.jones_probe import gain_intervals
from jones_disk import setup, settings, KEYS, SHIFT


def trial(row, data):
    true, held, refs, probes = data
    for key, tol in zip(KEYS, SHIFT):
        for radius in (1e-7, 1e-3, .07):
            args = settings(row, key, held)
            del args["inputs"]
            change = .8*radius
            args["readings"] = [v+(-1)**i*change*p[key]
                                for i, (v, p) in enumerate(zip(args["readings"], probes))]
            args["anchors"] = [(t, v-(-1)**i*change*row["ratio"]*probes[0][key], e)
                               for i, (t, v, e) in enumerate(args["anchors"])]
            for method, width in (("bounded", radius), ("locked", 0)):
                box = [1-width, 1+width]
                out = gain_intervals(**args, gains=[box]*16, anchor_gains=[box]*len(args["anchors"]))
                record = dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"],
                              ratio=row["ratio"], scale=row["scale"], radius=radius, quantity=key,
                              method=method, status=out["status"], denominator=out["denominator"])
                if out["status"] == "bounded":
                    a, bound = out["matrix"], out["operator_error"]
                    diff = np.linalg.norm(a-true[key], ord=2)
                    checks = []
                    for v, ref in zip(held, refs):
                        value = np.vdot(v, a@v).real
                        error = bound*np.vdot(v, v).real
                        sign = int(value > error+tol)-int(value < -error-tol)
                        checks.append(dict(value=value, reference=ref[key], error=error, sign=sign,
                                           wrong=bool(sign*ref[key] < -tol),
                                           covered=bool(abs(value-ref[key]) <= error+tol)))
                    record.update(difference=diff, operator_error=bound, matrix=bool(diff <= bound),
                                  checks=checks)
                yield record


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
