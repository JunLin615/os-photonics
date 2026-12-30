"""Independent signal gain drift. #1110 comment 8235543349."""
import json
import sys
from fractions import Fraction
import numpy as np
from os_photonics.jones_probe import gain_intervals, gain_predictions
from jones_disk import setup, settings, KEYS, SHIFT


def disturbed(row, key, held, probes, radius, offset):
    args = settings(row, key, held)
    bias = offset or 0
    change = .8*radius if offset is None else .0008
    args["readings"] = [v+(bias+(-1)**i*change)*p[key]
                        for i, (v, p) in enumerate(zip(args["readings"], probes))]
    args["anchors"] = [(t, v+(bias-(-1)**i*change)*row["ratio"]*probes[0][key], e)
                       for i, (t, v, e) in enumerate(args["anchors"])]
    return args


def trial(row, data, *, offset=None, query=False):
    true, held, refs, probes = data
    for key, tol in zip(KEYS, SHIFT):
        for radius in ((1e-7, 1e-3, .07) if offset is None else (.07,)):
            args = disturbed(row, key, held, probes, radius, offset)
            del args["inputs"]
            control = ("locked", 0, 0) if offset is None else ("common", .001, .069)
            for method, width, shared in (("bounded", radius, 0), control):
                box = [1-width, 1+width]
                config = dict(args, gains=[box]*16, anchor_gains=[box]*len(args["anchors"]),
                              gain_offset=(-shared, shared))
                out = gain_intervals(**config)
                record = dict(radius_nm=row["table"]["radius_nm"], fixed=row["fixed"],
                              ratio=row["ratio"], scale=row["scale"], radius=radius, quantity=key,
                              method=method, status=out["status"], denominator=out["denominator"])
                if offset is not None:
                    record["offset"] = offset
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
                if query:
                    out = gain_predictions(inputs=held, **config)
                    record["normalized"] = out
                    if out["status"] == "bounded":
                        for pair, ref in zip(out["predictions"], refs):
                            lo, hi = map(Fraction, pair)
                            value = Fraction(ref[key])
                            t = Fraction(tol)
                            sign = int(lo > t)-int(hi < -t)
                            out.setdefault("checks", []).append(dict(
                                sign=sign, covered=lo-t <= value <= hi+t, wrong=sign*value < -t))
                yield record


if __name__ == "__main__":
    # #1110 comments 8235583757 and 8235622704
    if sys.argv[1:] not in ([], ["--common"], ["--query"]):
        sys.exit("expected --common or --query")
    offsets = (-.068, .068) if sys.argv[1:] else (None,)
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if item["segments"] == 8 and item["forward_fraction"] == [.5, .5]:
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for bias in offsets:
                for record in trial(item, cache[r, w], offset=bias, query="--query" in sys.argv):
                    print(json.dumps(record, allow_nan=False))
