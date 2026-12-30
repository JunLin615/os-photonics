"""What uniform budget admits weak or opposite thermal projection? #7 8232361155."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_profile import cases
from os_photonics.readout_budget import search
from os_photonics.readout_sign import table, replay


def audit(record):
    if (record["n"] != 12 or record["axis"] != "z" or record["pair"] != [-2, 1, 2]
            or record["weights"][0] != [1, 0]):
        return
    for args, fine, rem, j, k in cases(record, grouped=True):
        a = np.array(args["problem"]["matrix"])
        r = args["rows"]
        ref = args["reference"]
        zero = table(training=a[:r], targets=record["training"][1:], tolerance=1e-9,
                     base=np.r_[args["problem"]["base"], np.zeros(len(ref)//2)],
                     limit=args["problem"]["limit"], transfer_K=a[r:-1], tails_K=args["tails_K"],
                     reference=ref, budget_K=0., signed_projection_K=a[-1], weak_K=1e-12)
        zero["base"] = args["problem"]["base"]
        for threshold in (1e-12, -1e-12):
            zero = dict(zero, bands=zero["bands"][:-1]+[[zero["bands"][-1][0], threshold]])
            trials = []
            lower = Fraction(0)
            upper = None
            for inset in (0., 1e-6, 1e-5, 1e-4):
                reserve, guard = min(inset*1e-5, 1e-9), inset*1e-9
                fit = search(problem=zero, rows=r, profiles=2, inset=inset, reserve=reserve, guard=guard)
                trial = dict(inset=inset, reserve=reserve, guard=guard, fit=fit)
                trials.append(trial)
                if "lower" not in fit:
                    continue
                lower = max(lower, Fraction(fit["lower"]))
                p = np.maximum(0., fit["fractions"])
                query = dict(args, fractions=p, budget_K=1.)
                refined = dict(zero, matrix=np.vstack([a[:r], fine, a[-1]]))
                try:
                    signal, error = replay(**query)
                    _, check = replay(**dict(query, problem=refined, tails_K=rem))
                except ValueError as exc:
                    trial["reason"] = str(exc)
                    continue
                trial.update(signed_K=str(signal), error_K=str(error), refined_K=str(check))
                if signal < threshold:
                    value = max(error, check)
                    upper = value if upper is None else min(value, upper)
                    if upper-lower <= 1e-14:
                        break
            out = dict(endpoint=k, threshold_K=threshold, lower_K=float(lower), trials=trials,
                       problem=zero)
            if upper is not None:
                assert lower <= upper
                out.update(upper_K=float(upper), width_K=float(upper-lower))
            yield out


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in audit(row):
            print(json.dumps(result, allow_nan=False))
