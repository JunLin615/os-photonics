"""Replace synthetic endpoint readings by optical quadrature. #7 8232499944."""
from fractions import Fraction
import json
import sys
import numpy as np
from green_thermal_modes import optical, point_heat
from heat_profile import boxes, DELAYS, L, response, q
from check_inscribed import columns
from os_photonics.cooling_points import observe
from os_photonics.readout_budget import search
from os_photonics.readout_sign import replay

GATES = [(t*1e6*L*L, .008*1e6*L*L) for t in DELAYS]
PHYS = dict(length_m=L, capacity_J_m3K=1e6, conductivity_W_mK=1.)
SELECT = [0, 1, 2, 3, 4, 8]


def flatten(values):
    return np.r_[values[0], values[1:, :4].ravel()]


def observed(record):
    pair = record["pair"]
    weights = [complex(*w) for w in record["weights"]]
    swap = record["axis"] == "z"
    frame = np.eye(3) if swap else np.eye(3)[[2, 0, 1]]
    _, regions = boxes(record["target"], swap)

    def data(i):
        return point_heat(optical(pair, weights, i), source="synthetic", axes_bench=frame)

    def readings(v, order):
        results = observe(**PHYS, points_m=v["points_m"]+L/2, power_W=v["power_W"],
                          receivers_m=regions[SELECT], gates=GATES, order=order)
        return tuple(flatten(results[key]) for key in ("rise_K", "tail_K"))

    coarse, fine = map(data, (0, 1))
    assert abs(fine["total_W"]-record["total_W"]) < 1e-22
    low, low_tail = readings(coarse, 32)
    ref, tail = readings(fine, 32)
    check, rest = readings(fine, 40)
    return ref, tail, check, rest, abs(low-ref)+low_tail+tail, abs(check-ref)+rest+tail


def matrices_for(record, readings):
    ref, tail = readings[:2]
    total = record["total_W"]
    full = record["target"]
    half = dict(full, widths_m=np.array(full["widths_m"])/2)
    train = np.hstack([columns(dict(record, target=t))[0][1:] for t in (full, half)])
    swap = record["axis"] == "z"
    src, regions = boxes(full, swap)
    src = np.vstack([src, boxes(half, swap)[0]])

    def matrices(order):
        data = [response(**PHYS, sources_m=src, receivers_m=regions[SELECT if i == 0 else SELECT[:4]],
                         time_s=t, duration_s=w, order=order) for i, (t, w) in enumerate(GATES)]
        return tuple(total*np.vstack([r[key] for r in data]) for key in ("response_K_W", "tail_K_W"))

    a, e = matrices(32)
    b, h = matrices(40)
    target = np.array(record["training"][1:])
    bounds = target[:, None]+np.array([-1e-9, 1e-9])
    bands = [list(row) for row in bounds]
    for value, err, row in zip(ref, tail, e):
        delta = q(err)+q(max(row))
        bands.append([float(q(value)-delta), float(q(value)+delta)])
    # Last row is a dummy zero objective. All signs are allowed.
    problem = dict(matrix=np.vstack([train, a, np.zeros(a.shape[1])]).tolist(),
                   bands=np.vstack([np.nextafter(bands, [-np.inf, np.inf]), [0., 0.]]).tolist(),
                   base=(np.array(full["deposited_W"])/total).tolist(),
                   limit=np.nextafter(record["relative_l1"]+1e-9, np.inf))

    return a, e, b, h, problem, len(train)


def estimate(record, readings, controls=False):
    a, e, b, h, problem, rows = matrices_for(record, readings)

    def run(pr, n):
        return fit_budget(record, readings, a, e, b, h, pr, n)

    if not controls:
        return run(problem, rows)
    # Sum of both masses bounds every movement between nonnegative
    # vectors. Round outwards even if the baseline sums slightly off one.
    free = np.nextafter(float(1+sum(map(q, problem["base"]))), np.inf)
    without = dict(problem, matrix=problem["matrix"][rows:],
                   bands=problem["bands"][rows:])
    return dict(full=run(problem, rows),
                no_movement=run(dict(problem, limit=free), rows),
                no_training=run(without, 0),
                support=run(dict(without, limit=free), 0))


def fit_budget(record, readings, a, e, b, h, problem, rows):
    ref, tail, check, rest, optical_gap, order_gap = readings
    trials = []
    lower = Fraction(0)
    upper = None
    for inset in (0., 1e-6, 1e-4, .01):
        reserve = min(inset*1e-5, 1e-9)
        fit = search(problem=problem, profiles=2, rows=rows, inset=inset,
                     reserve=reserve, guard=0.)
        trial = dict(fit=fit, inset=inset, reserve=reserve)
        trials.append(trial)
        if "lower" not in fit:
            continue
        lower = max(lower, Fraction(fit["lower"]))
        p = np.maximum(0., fit["fractions"])
        try:
            # Check normalized training and movement here. The reference
            # is external to this column space, so compare it below.
            replay(problem=problem, fractions=p, profiles=2, rows=rows,
                   reference=np.zeros_like(p), tails_K=e, budget_K=1.)
        except ValueError as exc:
            trial["reason"] = str(exc)
            continue
        mass = sum(map(q, p))
        x = [q(v)/mass for v in p]

        def error(matrix, tails, values, errors):
            def dot(row):
                return sum(q(v)*w for v, w in zip(row, x))
            return max(abs(dot(row)-q(v))+dot(t)+q(err)
                       for row, t, v, err in zip(matrix, tails, values, errors))

        expense = max(error(a, e, ref, tail), error(b, h, check, rest))
        trial["budget_K"] = str(expense)
        upper = expense if upper is None else min(upper, expense)
        if upper-lower < 1e-13:
            break
    if upper is not None:
        assert upper >= lower
    status = "unresolved"
    if max(max(optical_gap), max(order_gap)) <= 1e-13:
        if lower > 1e-12:
            status = "incompatible"
        elif upper is not None and upper <= 1e-12:
            status = "witness"
    return dict(axis=record["axis"], n=record["n"], reference_K=ref.tolist(),
                optical_gap_K=optical_gap.tolist(), order_gap_K=order_gap.tolist(),
                problem=problem, trials=trials, status=status, lower_K=float(lower),
                upper_K=None if upper is None else float(upper))


if __name__ == "__main__":
    cache = {}
    for record in map(json.loads, sys.stdin):
        axis = record["axis"]
        key = record["pair"][0], record["weights"][0][0], axis
        if record["kind"] != "interior" or key not in ((-2, 1., "z"), (-1, .5, "x")):
            continue
        if axis not in cache:
            cache[axis] = observed(record)
        result = estimate(record, cache[axis], controls=sys.argv[1:] == ["--controls"])
        print(json.dumps(result, allow_nan=False), flush=True)
