"""Independent profile fractions with shared site budgets. #7 8232302579."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_profile import cases, MODES
from os_photonics.source_minimum import minimize
from os_photonics.readout_sign import replay


def audit(record, entries=None):
    for args, fine, rem, j, k in (cases(record, grouped=True) if entries is None else entries):
        problem = args["problem"]
        reference = args["reference"]
        trials = []
        lower = upper = None
        for inset in (0., 1e-6, 1e-4, .001, .01):
            reserve = min(1e-9, inset*1e-5)
            fit = minimize(**problem, profiles=2, inset=inset, reserve=reserve)
            trial = dict(inset=inset, reserve=reserve, fit=fit)
            trials.append(trial)
            if "lower" not in fit:
                continue
            value = Fraction(fit["lower"])
            lower = value if lower is None else max(lower, value)
            p = np.maximum(0., fit["fractions"])
            try:
                signal, error = replay(**args, fractions=p)
            except ValueError as exc:
                trial["reason"] = str(exc)
                continue
            p /= p.sum()
            refined = max(abs(fine@(p-reference))+rem@(p+reference))
            trial.update(signed_K=str(signal), error_K=str(error), refined_K=refined)
            if refined <= args["budget_K"]:
                upper = signal if upper is None else min(upper, signal)
                if upper-lower <= 1e-13:
                    break
        status = "unresolved"
        if lower is not None and lower > 1e-12:
            status = "sign"
        elif upper is not None:
            if upper < -1e-12:
                status = "opposite"
            elif abs(upper) <= 1e-12:
                status = "weak_witness"
        result = dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                      n=record["n"], mode=MODES[j+5], endpoint=k, problem=problem,
                      trials=trials, status=status)
        if lower is not None:
            result["lower_K"] = float(lower)
        if upper is not None:
            assert lower <= upper
            result.update(upper_K=float(upper), width_K=float(upper-lower))
        yield result


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in audit(row):
            print(json.dumps(result, allow_nan=False), flush=True)
