"""Primal and dual audit of two unresolved delay cases. #7 8231848495."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_wings import boxes, entries, L
from os_photonics.cooling_receiver import response
from os_photonics.readout_sign import table, replay
from os_photonics.source_minimum import minimize


def cases(record):
    if record["n"] != 12 or record["axis"] != "z":
        return
    for train, mode, j, pair in entries(record):
        assert j == 6
        center = pair[1]
        delay = .004 if record["pair"][0] == -1 else .032
        total = record["total_W"]
        src, regions = boxes(record["target"], True)

        def data(order):
            out = response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                           time_s=delay*1e6*L*L, sources_m=src, receivers_m=regions[:4],
                           order=order)
            return out["response_K_W"]*total, out["tail_K_W"]*total

        a, e = data(32)
        fine, tail = data(40)
        for budget in ((1e-12, 1e-10, 1e-8) if delay == .004 else (1e-14, 1e-12, 1e-10)):
            nominal = center/total
            problem = table(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                            base=np.array(record["target"]["deposited_W"])/total,
                            limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                            transfer_K=a, tails_K=e, reference=nominal,
                            budget_K=budget, signed_projection_K=mode*total, weak_K=1e-12)
            trials = []
            lower = upper = None
            for inset in (0., 1e-6, 1e-4, .001, .01):
                reserve = min(1e-9, inset*1e-5)
                fit = minimize(**problem, inset=inset, reserve=reserve)
                trials.append(dict(inset=inset, reserve=reserve, fit=fit))
                if "lower" not in fit:
                    continue
                value = Fraction(fit["lower"])
                lower = value if lower is None else max(lower, value)
                p = np.maximum(0., fit["fractions"])
                try:
                    signal, err = replay(problem=problem, fractions=p, rows=len(train)-1,
                                         reference=nominal, tails_K=e, budget_K=budget)
                except ValueError as exc:
                    trials[-1]["reason"] = str(exc)
                    continue
                p /= p.sum()
                refined = max(abs(fine@(p-nominal))+tail@(p+nominal))
                trials[-1].update(projection_K=str(signal), error_K=str(err), refined_K=refined)
                if refined <= budget:
                    upper = signal if upper is None else min(upper, signal)
                    if upper-lower <= 1e-13:
                        break
            result = dict(delay=delay, budget_K=budget, trials=trials, problem=problem)
            if upper is not None:
                assert lower <= upper
                result.update(lower_K=float(lower), upper_K=float(upper), width_K=float(upper-lower),
                              sign=lower > 1e-12, opposite=upper < -1e-12, weak=abs(upper) <= 1e-12,
                              excludes_opposite=lower >= -1e-12)
            yield result


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
