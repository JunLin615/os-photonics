"""Change anchor powers under independent optical gain errors. #1110 comment 8235892232."""
from fractions import Fraction
import json
import sys
import numpy as np
from jones_gain import setup, disturbed, KEYS, SHIFT, gain_intervals, gain_predictions


def trial(row, data, all_pairs=False, background=False, slope=None):
    true, held, refs, probes = data
    original = row["ratio"]
    base = [original]*9
    schedules = {"old": base, "first_half": [.5]+base[1:], "first_dark": [0]+base[1:],
                 "last_dark": base[:-1]+[0], "all_dark": [0]*9}
    if background:
        schedules = {width: base for width in (1, 100, 10000, 1000000)}
    for key, tol in zip(KEYS, SHIFT):
        args = disturbed(row, key, held, probes, .07, None)
        del args["inputs"]
        box = [1-.07, 1+.07]
        for name, ratios in schedules.items():
            anchors = []
            for i, (t, y, e) in enumerate(args["anchors"]):
                gain = 1-(-1)**i*.8*.07
                anchors.append((t, y+gain*(ratios[i]-original)*probes[0][key], e))
            config = dict(args, gains=[box]*16, anchor_gains=[box]*9, anchors=anchors,
                          power_ratio=ratios, all_pairs=all_pairs)
            if background:
                e = Fraction(row["checks"][key]["error"])
                config["first_background"] = (e*(37-name), e*(37+name))
                if slope is not None:
                    config["first_slope"] = (e*(6-slope), e*(6+slope))
            out = gain_intervals(**config)
            pred = gain_predictions(**config, inputs=held)
            record = dict(radius_nm=row["table"]["radius_nm"], scale=row["scale"], fixed=row["fixed"],
                          quantity=key, method=name, denominator=out["denominator"], status=out["status"])
            if out["status"] == "bounded":
                a, bound = out["matrix"], out["operator_error"]
                delta = np.linalg.norm(a-true[key], ord=2)
                checks = []
                for v, ref, pair in zip(held, refs, pred["predictions"]):
                    z = np.vdot(v, a@v).real
                    width = bound*np.vdot(v, v).real
                    lo, hi = map(Fraction, pair)
                    value, t = Fraction(ref[key]), Fraction(tol)
                    sign = int(lo > t)-int(hi < -t)
                    uniform = int(z > width+tol)-int(z < -width-tol)
                    checks.append(dict(reference=ref[key], interval=pair, sign=sign,
                                       covered=lo-t <= value <= hi+t, wrong=sign*value < -t,
                                       uniform=uniform, uniform_wrong=uniform*value < -t,
                                       uniform_covered=bool(abs(z-ref[key]) <= width+tol)))
                record.update(difference=delta, error=bound, matrix=bool(delta <= bound), checks=checks)
            if background:
                record["all_pairs"] = all_pairs
            if slope is not None:
                record["slope"] = slope
            yield record


if __name__ == "__main__":
    # #1110 comments 8235918667, 8236018287, 8236040329
    if any(a not in ("--all", "--background", "--slope") for a in sys.argv[1:]):
        sys.exit("expected --all, --background or --slope")
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if (item["segments"] == 8 and item["ratio"] == .875
                and item["forward_fraction"] == [.5, .5]):
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for slope in ((1, 100) if "--slope" in sys.argv else (None,)):
                for record in trial(item, cache[r, w], all_pairs="--all" in sys.argv,
                                    background="--background" in sys.argv or slope is not None,
                                    slope=slope):
                    print(json.dumps(record, allow_nan=False))
