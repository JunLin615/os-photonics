"""Find and independently replay compatible heat-scale witnesses. #7 8233562203."""
from functools import lru_cache
import json
import sys
import numpy as np
from heat_scale_fit import (source, boxes, prepare, envelope, direct, inputs, L, PHYS, G, D,
                            PULSES, PAD)
from os_photonics.clock_fit import inner

BUDGET = 1e-12


def study(row, records, reserve):
    v = source(row, 1)
    args = dict(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                receivers_m=boxes(row["target"], False)[1])
    coarse, fine = [prepare(**args, order=n) for n in (48, 56)]
    models = {k: envelope(prepared=coarse, history=h, gates=G, offsets_s=D, radius=.01)
              for k, h in PULSES.items()}
    q = models["Q"]
    train = dict(q, coeff=q["coeff"][:, :4], error_K=q["error_K"][:, :4])

    @lru_cache(256)
    def check(key, shift):
        return direct(fine, 1+shift, PULSES[key])

    def bounds(key, shift, power):
        y, tail = check(key, shift)
        return power*y, power*tail+PAD

    for r in records:
        if r["count"] != 53 or r["prior"][0] == 1:
            continue
        shift, power = r["shift"], r["power"]
        z, e = bounds("Q", shift, power)
        target = z[:, :4, None]+(BUDGET-reserve-e[..., None])*np.array([-1., 1.])
        points = inner(model=train, boxes=r["fit"]["boxes"], bands_K=target, padding_K=PAD)
        candidates = [(t, u) for t, x, y in points for u in (x, y)]
        result = dict(shift=shift, power=power, candidates=len(candidates))
        if not candidates:
            yield dict(result, status="unresolved")
            continue
        t, u = np.array(candidates).T
        for k, model in models.items():
            start = 4 if k == "Q" else 0
            center, err = bounds(k, shift, power)
            y = np.einsum("ik,abk->iab", t[:, None]**np.arange(6), model["coeff"])
            y[:, model["divided"]] /= (1+t)[:, None, None]
            y *= u[:, None, None]
            pad = (model["error_K"]+PAD)*u[:, None, None]
            predicted = np.asarray(r[k]["prediction_K"])
            trials = []
            for gate, receiver in np.ndindex(predicted.shape[:2]):
                col = receiver+start
                actual = center[gate, col]
                budget = BUDGET-err[gate, 0]
                if max(abs(predicted[gate, receiver]-actual)) <= budget:
                    trials.append(dict(status="within"))
                    continue
                witnesses = []
                for sign in (-1, 1):
                    idx = np.argmax((sign*y-pad)[:, gate, col])
                    a, b = candidates[idx]
                    fit, residual = bounds("Q", a, b)
                    cost = np.max(abs(fit[:, :4]-z[:, :4])+residual+e)
                    held, h = bounds(k, a, b)
                    witnesses.append(dict(clock=a, power=b, cost_K=cost, rise_K=held[gate, col],
                                          error_K=h[gate, 0], valid=bool(cost <= BUDGET)))
                valid = [x for x in witnesses if x["valid"]]
                misses = any(abs(x["rise_K"]-actual)-x["error_K"]-err[gate, 0] > BUDGET for x in valid)
                span = (valid[1]["rise_K"]-valid[0]["rise_K"]-sum(v["error_K"] for v in valid)
                        if len(valid) == 2 else None)
                trials.append(dict(status="miss" if misses else "unresolved", witnesses=witnesses,
                                   target_K=actual, span_lower_K=span,
                                   separated=bool(span is not None and span > 2*BUDGET)))
            result[k] = trials
        yield result


if __name__ == "__main__":
    with open(sys.argv[1]) as stream:
        runs = list(map(json.loads, stream))
    for item in inputs():
        if item["axis"] == "x":
            for r in study(item, runs, 1e-17 if sys.argv[2:] == ["--reserve"] else 0.):
                print(json.dumps(r, allow_nan=False), flush=True)
