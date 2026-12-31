"""Continuous batch and receiver ranges for gated hot films."""
import argparse
from itertools import product
import json
from math import prod
import sys

import numpy as np
from scipy.optimize import linprog

from . import film_array, film_feedback, film_instrument


def _interval(bounds):
    a, b = film_instrument._array(bounds, (2,))
    if a > b:
        raise ValueError("reversed interval")
    return a, b


def _trajectory(exposure, scenario):
    if "feedback" not in exposure:
        return film_array.solve(**exposure, **scenario)
    from . import space_feedback
    if set(exposure)!={"feedback","film"} or "transient" not in exposure["film"]:
        raise ValueError("use film and feedback with a transient schedule")
    options = exposure["feedback"]
    bench = options["bench"]
    if any(bench.get(k) is not None for k in ("network","returns")):
        raise ValueError("receiver modes require an unloaded external bench")
    answer = space_feedback.solve(film=dict(**exposure["film"], **scenario), **options)
    if answer["status"]!="converged":
        raise ValueError("unresolved feedback: "+answer["status"])
    history = [dict(time_s=h["time_s"], received=h["bench"]["received"],
                    residual=h["residuals_sqrt_W"][-1])
               for h in answer["history"]]
    return dict(status="converged",history=history,
                windows=[j for j,w in enumerate(bench["windows"]) for _ in w.get("modes",[])],
                wavelength_nm=bench["wavelength_nm"],
                linked={i for port in options["ports"] for i in port["modes"]})


def _gate(result, model, row):
    """Integrate right-endpoint currents, clipping both partial bins."""
    if result["status"] != "converged":
        raise ValueError("unresolved thermal trajectory")
    start, stop = _interval(row["gate_s"])
    if "linked" in result:
        if "footprint" in row or "detector" not in row or not 0 <= start < stop <= result["history"][-1]["time_s"]:
            raise ValueError("specify detector modes and an in-range shutter")
        detector = row["detector"]
        modes = detector["sp_modes"]
        if (len(modes)!=2 or modes[0]==modes[1] or any(type(i) is not int or
                not 0<=i<len(result["history"][0]["received"]) or i in result["linked"] for i in modes)):
            raise ValueError("need two distinct free receiver modes in s,p order")
        if result["windows"][modes[0]]!=result["windows"][modes[1]]:
            raise ValueError("s,p must refer to the same receiver window")
    elif "detector" in row:
        raise ValueError("detector needs a feedback exposure")
    else:
        footprint = row["footprint"]
        if (not footprint or len(set(footprint)) != len(footprint)
                or not set(footprint) <= result["patches"].keys()
                or not 0 <= start < stop <= result["history"][-1]["time_s"]):
            raise ValueError("check footprint and exposure gate")
    charge = previous = 0.
    port = {"reflection": 0, "transmission": 2}[model["port"]]
    for step in result["history"]:
        end = step["time_s"]
        overlap = min(stop, end)-max(start, previous)
        previous = end
        if overlap <= 0:
            continue
        if "linked" in result:
            rays = [dict(wavelength_nm=result["wavelength_nm"],angle_deg=detector["angle_deg"],
                         sp_sqrt_W=[step["received"][m] for m in modes])]
        else:
            rays = [dict(wavelength_nm=f["wavelength_nm"], angle_deg=f["angle_deg"],
                         sp_sqrt_W=f["outgoing"][port:port+2])
                    for p in footprint for f in step["patches"][p]["fields"]]
        readout = film_instrument.read(model, rays)
        if readout["status"] != "covered":
            raise ValueError("receiver outside domain")
        charge += readout["current_A"]*overlap
    return float(charge/(stop-start))


def _table(lot, rows, models, exposures):
    knots = film_instrument._array(lot["knots"], (len(lot["knots"]),))
    if (len(knots) < 2 or not np.all(np.diff(knots) > 0)
            or knots[0] != -1 or knots[-1] != 1):
        raise ValueError("use increasing process knots spanning [-1,1]")
    if any(term[0] not in ("bath_shift_K", "process") for term in lot["axis"]):
        raise ValueError("only process and bath vary by batch")
    samples = {r["id"]: [] for r in rows}
    residuals = {}
    for x in sorted([*knots, *((knots[1:]+knots[:-1])/2)]):
        scenario = film_array._affine(lot["center"], {"axis": lot["axis"]}, [x])
        cache = {}
        for row in rows:
            e = row["exposure"]
            if e not in cache:
                cache[e] = _trajectory(exposures[e],scenario)
                if "linked" in cache[e]:
                    residuals.setdefault(e,[]).append(max(h["residual"] for h in cache[e]["history"]))
            samples[row["id"]].append(_gate(cache[e], models[row["receiver"]], row))
    tables = {}
    for row in rows:
        values = np.array(samples[row["id"]])
        endpoints = values[::2]
        mismatch = values[1::2]-(endpoints[1:]+endpoints[:-1])/2
        tables[row["id"]] = dict(current_A=endpoints.tolist(), midpoint_delta_A=mismatch.tolist(),
                                 within_allowance=bool(np.all(abs(mismatch) <= row["error_A"])))
        if row["exposure"] in residuals:
            tables[row["id"]]["max_feedback_residual_sqrt_W"] = max(residuals[row["exposure"]])
    return tables


def _optimize(constraints, numerator, denominator):
    """Extrema of a linear fraction on a polytope in normalized coordinates."""
    # y = [1, x] / denominator(x), so |y_i| <= y_0. Keep y_0 positive
    # through the normalization equality and strictly positive gain bounds.
    A = np.array(constraints)
    A = A/np.maximum(np.abs(A).max(axis=1, keepdims=True), 1e-300)
    extrema = []
    for sign in (1, -1):
        objective = sign*numerator/max(np.max(abs(numerator)), 1e-300)
        sol = linprog(objective, A_ub=A, b_ub=np.zeros(len(A)),
                      A_eq=[denominator], b_eq=[1.], bounds=[(0, None)]+[(None, None)]*(A.shape[1]-1),
                      method="highs", options={"primal_feasibility_tolerance": 1e-9,
                                               "dual_feasibility_tolerance": 1e-9})
        if sol.status == 2 and not extrema:
            return None
        if not sol.success or sol.x[0] <= 0 or np.max(A@sol.x)/sol.x[0] > 1e-8:
            raise ArithmeticError("unresolved batch optimization: "+sol.message)
        extrema.append(float(numerator@sol.x))
    return extrema


def solve(*, models, lots, meters, exposures, records, max_cells):
    """Joint standards and witnesses, followed by frozen blind and system bands."""
    if (not lots or not meters or models.keys() != meters.keys()
            or type(max_cells) is not int or max_cells < 1):
        raise ValueError("need batches, matching receivers and a positive cell budget")
    size = prod(len(spec["knots"])-1 for spec in lots.values())
    if size > max_cells:
        raise ValueError("joint process grid exceeds max_cells")
    used = {obs["id"].strip() for model in models.values() for obs in model["observations"]}
    roles = {}
    groups = {k: [] for k in lots}
    for row in records:
        name, split = row["id"], row["split"]
        if (not name.strip() or name != name.strip() or name in used
                or split not in ("standard", "hot", "blind", "system")
                or not row["source"].strip() or row["kind"] not in ("synthetic", "measured", "target")
                or (split == "system") != (row["kind"] == "target")
                or not 0 <= row["error_A"] < np.inf):
            raise ValueError("check record identity, role, provenance and error budget")
        used.add(name)
        _interval(row["interval_A"])
        if split == "standard":
            if not np.isfinite(row["reference_A"]):
                raise ValueError("need a reference current")
        else:
            groups[row["lot"]].append(row)
            if split != "system" and roles.setdefault(row["exposure"], split) != split:
                raise ValueError("separate hot and blind exposure keys")
    if (not all(groups.values()) or not any(r["split"] == "hot" for r in records)
            or not any(r["split"] == "system" for r in records)):
        raise ValueError("register every lot and include hot and system readings")

    # Each receiver has independent affine drift, specified at its clock endpoints.
    # All forms start with a constant coefficient, then one normalized variable per axis.
    labels = [["lot", k] for k in lots]
    bounds = [[-1., 1.] for k in lots]
    for name, meter in meters.items():
        start, end = _interval(meter["clock_s"])
        if start == end:
            raise ValueError("need distinct drift endpoints")
        for key in ("inverse_gain", "offset_A"):
            if len(meter[key]) != 2:
                raise ValueError("expected two drift ranges")
            for i, pair in enumerate(meter[key]):
                low, high = _interval(pair)
                if key == "inverse_gain" and low <= 0:
                    raise ValueError("inverse gain must stay positive")
                bounds.append([float(low), float(high)])
                labels.append(["meter", name, key, i])
    one, *axes = np.eye(len(labels)+1)
    forms = {tuple(label): (a+b)/2*one+(b-a)/2*axis
             for label, (a, b), axis in zip(labels, bounds, axes)}
    drifts = {}
    for row in records:
        m = row["receiver"]
        a, b = meters[m]["clock_s"]
        if not a <= row["clock_s"] <= b:
            raise ValueError("cannot extrapolate receiver drift")
        u = (row["clock_s"]-a)/(b-a)
        drifts[row["id"]] = [(1-u)*forms["meter", m, k, 0]+u*forms["meter", m, k, 1]
                              for k in ("inverse_gain", "offset_A")]
    tables = {}
    for name, lot in lots.items():
        tables.update(_table(lot, groups[name], models, exposures))

    cells = []
    parameters = []
    predictions = {r["id"]: [] for r in records if r["split"] in ("blind", "system")}
    for indices in product(*(range(len(s["knots"])-1) for s in lots.values())):
        constraints = [sign*axis-one for axis in axes for sign in (-1, 1)]
        currents = {}
        for (lot, spec), i in zip(lots.items(), indices):
            x = forms["lot", lot]
            left, right = spec["knots"][i:i+2]
            constraints.extend([left*one-x, x-right*one])
            for row in groups[lot]:
                key = row["id"]
                a, b = tables[key]["current_A"][i:i+2]
                currents[key] = a*one+(b-a)*(x-left*one)/(right-left)
        for row in records:
            if row["split"] in ("blind", "system"):
                continue
            key = row["id"]
            current = row["reference_A"]*one if row["split"] == "standard" else currents[key]
            g, offset = drifts[key]
            lo, hi = row["interval_A"]
            pad = row["error_A"]*one
            constraints.extend([lo*g+offset-current-pad, current-pad-hi*g-offset])
        if _optimize(constraints, one, one) is None:
            continue
        parameters.append([_optimize(constraints, f, one) for f in forms.values()])
        cells.append(dict(segments=dict(zip(lots, indices)), inequalities=np.array(constraints).tolist()))
        for row in records:
            key = row["id"]
            if key in predictions:
                g, offset = drifts[key]
                signal = currents[key]-offset
                pad = row["error_A"]*one
                predictions[key].append([_optimize(constraints, signal-pad, g)[0],
                                         _optimize(constraints, signal+pad, g)[1]])

    report = dict(labels=labels, prior=bounds, cells=cells, attempted_cells=size, tables=tables,
                  midpoint_failures=[k for k, v in tables.items() if not v["within_allowance"]],
                  records=records, receiver_sources={k: m["source"] for k, m in models.items()})
    if not cells:
        return dict(report, status="empty_surrogate")
    def hull(ranges):
        return [min(r[0] for r in ranges), max(r[1] for r in ranges)]
    report["posterior"] = [hull(r) for r in zip(*parameters)]
    bands = {}
    for row in records:
        key = row["id"]
        if key in predictions:
            ranges = predictions[key]
            a, b = row["interval_A"]
            lo, hi = hull(ranges)
            duration = row["gate_s"][1]-row["gate_s"][0]
            check = ("inside" if a <= lo and hi <= b else
                     "outside" if all(y < a or x > b for x, y in ranges) else "overlap")
            bands[key] = dict(split=row["split"], interval_A=[lo, hi], charge_C=[lo*duration, hi*duration],
                              by_cell_A=ranges, check=check)
    return dict(report, status="midpoint_mismatch" if report["midpoint_failures"] else "conditional",
                bands=bands)


def example():
    """Two synthetic runs, separate standard clocks and a partial shutter."""
    models = film_feedback.example()["models"]
    exposures = film_array.example()["exposures"]
    exposures["coupon"]["layers"][0]["thickness_nm"] = 105.
    for e in exposures.values():
        e["layers"][0].update(n_v=[2., .1], n_z=[2., .1], dk_per_K=.001)
        e["transient"] = dict(capacity_J_m3K=[2e6], frames=[
            dict(step_s=3e-6, steps=2, power_scale=dict(left=1., right=1.)),
            dict(step_s=2e-6, steps=1, power_scale=dict(left=.1, right=0.))])
    lots = {name: dict(center=dict(process=dict(batch=dict(scale=1.)), bath_shift_K=0.),
                       axis=[["process", "batch", "scale", .04]], knots=[-1., 0., 1.])
            for name in ("A", "B")}
    meters = {m: dict(clock_s=[0., 100.], inverse_gain=[[.9, 1.1], [.9, 1.1]],
                      offset_A=[[-1e-5, 1e-5], [-1e-5, 1e-5]]) for m in models}
    records = []
    for m, sign in (("R", 1), ("T", -1)):
        for t in (0, 100):
            for j, current in enumerate((0., .003)):
                reading = (current-sign*2e-6)/(1.+sign*t*.0002)
                records.append(dict(id=f"{m}-{t}-{j}", split="standard", receiver=m, clock_s=t,
                                    reference_A=current, interval_A=[reading-1e-7, reading+1e-7],
                                    kind="synthetic", source="synthetic current source", error_A=0.))
    for lot, t, reading in (("A", 25, .00241199054), ("B", 75, .00248948253)):
        for split, meter, gate, limits in (
                ("hot", "T", [0., 6e-6], [reading-1e-6, reading+1e-6]),
                ("blind", "R", [1e-6, 5e-6], [.0004, .0008]),
                ("system", "T", [4e-6, 7e-6], [.0014, .002])):
            records.append(dict(id=lot+split, split=split, lot=lot, receiver=meter, clock_s=t,
                                exposure="coupon" if split == "hot" else "part",
                                gate_s=gate, footprint=["left", "right"], interval_A=limits,
                                kind="target" if split == "system" else "synthetic",
                                source="synthetic illustration", error_A=1e-6))
    return dict(models=models, meters=meters, lots=lots, exposures=exposures, records=records, max_cells=4)


def bench_example():
    """Both lots share a two-patch return path and a free detector-mode pair."""
    from . import space_feedback
    job = example()
    options = space_feedback.example()
    del options["film"]
    from copy import deepcopy
    job["exposures"]["bench"] = dict(film=deepcopy(job["exposures"]["part"]), feedback=options)
    for row in job["records"]:
        if row["split"]=="system":
            del row["footprint"]
            row.update(exposure="bench",detector=dict(sp_modes=[4,5],angle_deg=0),
                       interval_A=[0.,1e-5],error_A=1e-8)
    return job


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    print(json.dumps(example() if args.example else solve(**json.load(sys.stdin)), allow_nan=False))
