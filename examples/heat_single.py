"""Add a single side-region reading to the grouped challenge. #7 8232413271."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_profile import boxes, L, DELAYS, response, table, cases
from heat_grouped import audit


def single(record, combinations=None):
    # Each schedule contains a list of (delay index, one-based region).
    schedules = combinations or [[(i, 5)] for i in range(len(DELAYS))]
    count = 8 if combinations else 1
    for entry in cases(record, grouped=True):
        args, fine, rem, j, k = entry
        problem = args["problem"]
        ref = args["reference"]
        if k == 0:
            target = record["target"]
            small = dict(target, widths_m=np.array(target["widths_m"])/2)
            src, regions = boxes(target, j == 6)
            src = np.vstack([src, boxes(small, j == 6)[0]])

            def matrices(order):
                outputs = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                                    sources_m=src, receivers_m=regions[4:4+count], order=order,
                                    time_s=t*1e6*L*L, duration_s=.008*1e6*L*L) for t in DELAYS]
                return tuple(record["total_W"]*np.vstack([row[key] for row in outputs])
                             for key in ("response_K_W", "tail_K_W"))

            extra, tails = matrices(32)
            refined, more = matrices(40)
        original = next(audit(record, [entry]))
        old = None
        if original["status"] == "opposite":
            witness = min((trial for trial in original["trials"]
                           if trial.get("refined_K", np.inf) <= args["budget_K"]),
                          key=lambda trial: Fraction(trial["signed_K"]))
            x = np.maximum(0., witness["fit"]["fractions"])
            x /= x.sum()
            old = abs(refined@(x-ref))+more@(x+ref)
        r = args["rows"]
        a = np.array(problem["matrix"])
        for schedule in schedules:
            i = [time*count+region-5 for time, region in schedule]
            new_tail = np.vstack([args["tails_K"], tails[i]])
            updated = table(training=a[:r], targets=record["training"][1:], tolerance=1e-9,
                            base=np.r_[problem["base"], np.zeros(len(ref)//2)],
                            limit=problem["limit"], transfer_K=np.vstack([a[r:-1], extra[i]]),
                            tails_K=new_tail, reference=ref, budget_K=args["budget_K"],
                            signed_projection_K=a[-1], weak_K=1e-12)
            updated["base"] = problem["base"]
            assert updated["bands"][:-len(i)-1] == problem["bands"][:-1]
            extended = (dict(args, problem=updated, tails_K=new_tail), np.vstack([fine, refined[i]]),
                        np.vstack([rem, more[i]]), j, k)
            result = next(audit(record, [extended]))
            if combinations:
                yield dict(schedule=[(DELAYS[t], region) for t, region in schedule],
                           original=original["status"],
                           previous_error_K=None if old is None else old[i].tolist(), **result)
            else:
                yield dict(time=DELAYS[i[0]], original=original["status"],
                           previous_error_K=None if old is None else old[i[0]], **result)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in single(row):
            print(json.dumps(result, allow_nan=False), flush=True)
