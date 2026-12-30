"""Minimum site redistribution for optical gate measurements. #7 8232608859."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_observed import matrices_for, observed, columns, q
from os_photonics.source_movement import search
from os_photonics.source_minimum import minimize

BUDGET = 1e-12


def audit(record):
    readings = observed(record)
    ref, tail, check, rest, optical_gap, order_gap = readings
    if max(max(optical_gap), max(order_gap)) > 1e-13:
        return dict(status="unresolved_reference")
    a, e, b, h, problem, rows = matrices_for(record, readings)
    matrix = np.array(problem["matrix"][:-1])
    bands = np.array(problem["bands"][:-1])
    bands[rows:] = np.nextafter(bands[rows:]+[-BUDGET, BUDGET], [-np.inf, np.inf])
    data = dict(matrix=matrix, bands=bands, base=problem["base"], profiles=2)
    n = len(problem["base"])
    j = 6 if record["axis"] == "z" else 5
    full = record["target"]
    half = dict(full, widths_m=np.array(full["widths_m"])/2)
    mode = record["total_W"]*np.hstack([columns(dict(record, target=t))[1][j] for t in (full, half)])

    def inspect(trial, limit=None):
        p = np.maximum(0., trial["fit"]["fractions"])
        mass = sum(map(q, p))
        x = [q(v)/mass for v in p]

        def dot(row):
            return sum(q(v)*w for v, w in zip(row, x))

        movement = sum(abs(x[i]+x[i+n]-q(v)) for i, v in enumerate(problem["base"]))
        if any(not q(lo) <= dot(r) <= q(hi) for r, (lo, hi) in zip(matrix[:rows], bands)):
            trial["reason"] = "training"
            return

        def error(cols, tails, reference, err):
            return max(abs(dot(r)-q(v))+dot(t)+q(u) for r, t, v, u in zip(cols, tails, reference, err))

        cost = max(error(a, e, ref, tail), error(b, h, check, rest))
        trial.update(cost_K=str(cost), movement=str(movement), signal_K=str(dot(mode)))
        if cost > q(BUDGET):
            trial["reason"] = "detector"
        elif limit is not None and movement > q(limit):
            trial["reason"] = "movement"
        else:
            return movement

    trials = []
    lo, hi = Fraction(0), None
    for inset in (0., 1e-6, 1e-4, .001):
        fit = search(**data, inset=inset)
        trials.append(dict(fit=fit, inset=inset))
        if "lower" not in fit:
            continue
        lo = max(lo, Fraction(fit["lower"]))
        value = inspect(trials[-1])
        if value is not None:
            hi = value if hi is None else min(hi, value)
            if hi-lo <= 1e-7:
                break
    result = dict(axis=record["axis"], original=problem["limit"], trials=trials,
                  lower=float(lo), reference_K=record["reference_K"][j])
    if hi is None:
        return dict(result, status="unresolved")
    assert lo <= hi
    limit = np.nextafter(float(hi+q(1e-7)), np.inf)
    endpoints = []
    for sign in (1., -1.):
        study = dict(data, matrix=np.vstack([matrix, sign*mode]), bands=np.vstack([bands, [0., 0.]]))
        attempts = []
        for inset in (0., 1e-6, 1e-4, .001):
            reserve = min(1e-9, inset*1e-5)
            fit = minimize(**study, limit=limit, inset=inset, reserve=reserve)
            trial = dict(fit=fit, inset=inset, reserve=reserve)
            attempts.append(trial)
            if "lower" in fit and inspect(trial, limit) is not None:
                break
        endpoints.append(dict(sign=sign, trials=attempts))
    result.update(status="bracketed", upper=float(hi), width=float(hi-lo), limit=limit,
                  projection=endpoints, assessment="unresolved")
    bounds = []
    for endpoint in endpoints:
        valid = [Fraction(t["fit"]["lower"]) for t in endpoint["trials"] if "lower" in t["fit"]]
        if not valid:
            return result
        bounds.append(max(valid)*int(endpoint["sign"]))
    left, right = bounds
    assert left <= right
    result["outer_K"] = [np.nextafter(float(left), -np.inf), np.nextafter(float(right), np.inf)]
    reference = q(result["reference_K"])
    if record["valid"][j] and (left > q(1e-12) or right < -q(1e-12)):
        tolerance = abs(reference)/100
        if right < reference-tolerance or left > reference+tolerance:
            result["assessment"] = "excluded_1pct"
        elif reference-tolerance <= left and right <= reference+tolerance:
            result["assessment"] = "within_1pct"
    return result


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        key = row["pair"][0], row["weights"][0][0], row["axis"]
        if row["n"] == 12 and row["kind"] == "interior" and key in ((-2, 1., "z"), (-1, .5, "x")):
            print(json.dumps(audit(row), allow_nan=False), flush=True)
