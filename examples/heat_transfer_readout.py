"""Can an alternative source also match the four regional readings? #7 8230933844."""
import json
import sys
import numpy as np
from scipy.optimize import linprog
from check_inscribed import check, columns, L, MODES
from os_photonics.thermal_receiver import response
from os_photonics.thermal_modes import project


def detectors(target, swap, order=64):
    width = np.array(target["widths_m"])
    xyz = np.array(target["centers_m"])+L/2
    sources = xyz[..., None]+width[..., None]*np.array([-.5, .5])
    boxes = np.array([[x, [.375, .625], z] for z in ([0., .125], [.875, 1.])
                      for x in ([0., .5], [.5, 1.])])*L
    if swap:
        boxes = boxes[:, [1, 0, 2]]
    data = response(length_m=L, conductivity_W_mK=1., sources_m=sources,
                    receivers_m=boxes, order=order)
    return data["response_K_W"], data["tail_K_W"]


def search(record, train, mode, transfer, tail, center, budget):
    total = record["total_W"]
    base = np.array(record["target"]["deposited_W"])/total
    n = len(base)
    movement = record["relative_l1"]
    # Scale all temperature constraints by the largest row coefficient.
    a = total*transfer
    scale = np.max(abs(a), axis=1)
    reading = transfer@center
    margin = budget-tail@center-total*tail.max(axis=1)
    if min(margin) <= 0:
        return dict(status="tail_unresolved")
    t = a/scale[:, None]
    zeros = np.zeros_like(t)
    eye = np.eye(n)
    ub = np.block([[eye, -eye], [-eye, -eye],
                   [np.zeros((1, n)), np.ones((1, n))], [t, zeros], [-t, zeros]])
    objective = np.sign(mode@center)*mode/np.max(abs(mode))
    eq = np.hstack([train, np.zeros_like(train)])
    for inset in (0., .01):
        radius = (1-inset)*margin
        upper = np.r_[base, -base, movement, (reading+radius)/scale, (-reading+radius)/scale]
        fit = linprog(np.r_[objective, np.zeros(n)], A_eq=eq, b_eq=record["training"],
                      A_ub=ub, b_ub=upper, method="highs",
                      options=dict(primal_feasibility_tolerance=1e-10,
                                   dual_feasibility_tolerance=1e-10))
        if not fit.success:
            continue
        fractions = np.maximum(0, fit.x[:n])
        p = fractions*total
        signal = mode@p
        error = abs(transfer@p-reading)+tail@(p+center)
        residual = max(abs(train@fractions-record["training"]))
        cost = np.sum(abs(fractions-base))
        if (residual <= 1e-9 and cost <= movement+1e-9 and max(error) <= budget
                and abs(signal) > 1e-12 and signal*(mode@center) < 0):
            return dict(status="witness", power_W=p.tolist(), projection_K=signal,
                        error_K=error.tolist(), relative_l1=cost, residual=residual, inset=inset)
    return dict(status="no_witness")


def cases(record):
    if record["kind"] != "interior":
        return
    flags = check(record)["tied"]
    train, obs = columns(record)
    for j, item in enumerate(flags):
        if not item or not item["opposite"]:
            continue
        if j not in (5, 6):
            raise ValueError("unexpected sign ambiguity")
        mode = obs[j]
        pair = np.array([row["power_W"] for row in record["tied"][j][:2]])
        transfer, tail = detectors(record["target"], j == 6)
        refined, remainder = detectors(record["target"], j == 6, 80)
        values = pair@transfer.T
        uncertainty = pair@tail.T
        gap = abs(values[0]-values[1])-uncertainty.sum(axis=0)
        for budget in (1e-14, 1e-12, 1e-10, 1e-8):
            results = [search(record, train, mode, transfer, tail, p, budget) for p in pair]
            for center, alt in zip(pair, results):
                if alt["status"] != "witness":
                    continue
                p = np.array(alt["power_W"])
                test = project(points_m=record["target"]["centers_m"], power_W=p,
                               widths_m=record["target"]["widths_m"], conductivity_W_mK=1.,
                               lengths_m=[L]*3, origin_m=[-L/2]*3, modes=MODES)
                np.testing.assert_allclose(test["projection_K"][j+5], alt["projection_K"],
                                           rtol=1e-10, atol=1e-19)
                alt["refined_error_K"] = max(abs(refined@(p-center))+remainder@(p+center))
                alt["refined_pass"] = bool(alt["refined_error_K"] <= budget)
            yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                       n=record["n"], mode=MODES[j+5], budget_K=budget,
                       projections_K=(pair@mode).tolist(), values_K=values.tolist(),
                       tails_K=uncertainty.tolist(), separated=bool(max(gap) > 2*budget),
                       alternatives=results)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
