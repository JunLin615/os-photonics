"""Continuous batch and receiver ranges for gated hot films."""
import argparse
from itertools import combinations, permutations, product
import json
from math import factorial, prod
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
    if "comb" in bench:
        history = [dict(time_s=h["time_s"], bench=dict(emitted=h["bench"]["emitted"]),
                        residual=h["residuals_sqrt_W"][-1]) for h in answer["history"]]
        return dict(status="converged", history=history, comb=bench,
                    linked={i for port in options["ports"] for i in port["modes"]})
    history = [dict(time_s=h["time_s"], received=h["bench"]["received"],
                    residual=h["residuals_sqrt_W"][-1])
               for h in answer["history"]]
    return dict(status="converged",history=history,
                windows=[j for j,w in enumerate(bench["windows"]) for _ in w.get("modes",[])],
                wavelength_nm=bench["wavelength_nm"],
                linked={i for port in options["ports"] for i in port["modes"]})


def _transfer(curves, key, clock):
    curve = curves[key]
    a, b = curve["clock_s"]
    if not a <= clock <= b:
        raise ValueError("cannot extrapolate complex reference")
    u = (clock-a)/(b-a)
    return (1-u)*complex(curve["re0"], curve["im0"]) + u*complex(curve["re1"], curve["im1"])


def _read(model, rays, row, references):
    if "reference" in row:
        reference = row["reference"]
        w, a, z = film_instrument._ray(reference)
        if (len(rays) != 1 or w != rays[0]["wavelength_nm"] or a != rays[0]["angle_deg"]
                or not reference["plane"].strip() or not reference["source"].strip()):
            raise ValueError("need one matched coherent mode, plane and reference source")
        if "transfer" in reference:
            z *= _transfer(references, reference["transfer"], row["clock_s"])
        field = film_instrument._ray(rays[0])[2]+z
        rays = [dict(rays[0], sp_sqrt_W=[[v.real, v.imag] for v in field])]
    readout = film_instrument.read(model, rays)
    if readout["status"] != "covered":
        raise ValueError("receiver outside domain")
    return readout["current_A"]


def _comb_response(model, row, references, plane, waves):
    cal = model["comb"]
    if (not waves or list(cal["wavelengths_nm"]) != waves or not cal["source"].strip()
            or not cal["plane"].strip() or cal["plane"] != plane
            or min(film_instrument._array(waves, (len(waves),))) <= 0 or len(set(waves)) != len(waves)):
        raise ValueError("match calibrated comb plane and wavelength order")
    response = film_instrument._array(cal["responsivity_A_W"], (len(waves),))
    phase = film_instrument._array(cal["phase_rad"], (len(waves),))
    dark = float(film_instrument._array(model["dark_A"], ()))
    if min(response) < 0 or max(response) <= 0:
        raise ValueError("need nonnegative responsivities and one sensitive carrier")
    field = np.sqrt(response)*np.exp(1j*phase)
    if "transfers" in cal:
        keys = cal["transfers"]
        if not isinstance(keys, list) or len(keys) != len(waves):
            raise ValueError("supply a transfer key or null per carrier")
        for i, key in enumerate(keys):
            if key is not None:
                if key not in references:
                    raise ValueError("missing comb transfer calibration")
                field[i] *= _transfer(references, key, row["clock_s"])
    return field, dark


def _electronics(cal):
    settings = cal["electronics"]
    tau, initial = film_instrument._array([settings["tau_s"], settings["initial_A"]], (2,))
    if tau < 0:
        raise ValueError("negative receiver time constant")
    return tau, initial


def _comb_anchor(model, row, references):
    """Known constant phase-locked fields after projection at the receiver plane."""
    from .space_paths import C
    from .space_guide import _complex
    signal = row["signal"]
    waves = list(signal["wavelengths_nm"])
    factors, dark = _comb_response(model, row, references, signal["plane"], waves)
    lo, hi = _interval(row["gate_s"])
    if not 0 <= lo < hi or "detector" in row:
        raise ValueError("need a positive gate and already projected standard")
    z = factors*_complex(signal["projected_sqrt_W"], (len(waves),))
    freq = C*1e6/np.asarray(waves)
    delta = freq[:, None]-freq
    if "electronics" in model["comb"]:
        from .comb_meter import _advance
        tau, initial = _electronics(model["comb"])
        # Projected standards switch on at t=0 on the same local clock as the film.
        field = np.stack((z,z))
        if lo:
            initial,_ = _advance(2*np.pi*delta,field,lo,lo,tau,dark,initial)
        _,charge = _advance(2*np.pi*delta,field,hi,hi-lo,tau,dark,initial)
        return float(charge/(hi-lo))
    pair = z[:, None]*z.conj()*np.exp(-1j*np.pi*delta*(lo+hi))*np.sinc(delta*(hi-lo))
    return float(pair.real.sum()+dark)


def _contacts(result, model, row, references, timing):
    """Filter each physical contact before applying signed electrical weights."""
    from .comb_meter import detect
    if "jitter" in row:
        distribution = row["jitter"]
        key = row["trigger"]
        nominal = timing[key]
        offsets = distribution["offsets_s"]
        probabilities = distribution["probabilities"]
        if (not distribution["source"].strip() or not offsets
                or len(offsets)!=len(probabilities)
                or set(distribution)!={"source","offsets_s","probabilities"}):
            raise ValueError("supply sourced paired trigger offsets and masses")
        p = film_instrument._array(probabilities,(len(offsets),))
        film_instrument._array(offsets,(len(offsets),))
        if min(p)<=0 or abs(p.sum()-1)>1e-12:
            raise ValueError("use positive jitter masses summing to one")
        p = p/p.sum()
        single = dict(row)
        del single["jitter"]
        samples = []
        for offset in offsets:
            clock = dict(nominal,delay_s=nominal.get("delay_s",0.)+offset)
            samples.append(_contacts(result,model,single,references,{**timing,key:clock}))
        charges = np.array([s["charge_C"] for s in samples])
        q = float(p@charges)
        a,b = row["gate_s"]
        return dict(charge_C=q,current_A=q/(b-a),jitter=distribution,samples=samples,
                    sigma_C=float(np.sqrt(p@(charges-q)**2)),
                    support_C=[float(min(charges)),float(max(charges))])
    bank = model["comb"]["contacts"]
    detector = row["detector"]
    if (set(detector) != {"contacts", "plane"} or "reference" in row or "footprint" in row
            or not bank or bank.keys() != detector["contacts"].keys()):
        raise ValueError("register every contact at one plane")
    bench = result["comb"]
    waves = [ch["wavelength_nm"] for ch in bench["comb"]]
    contacts = {}
    gates = []
    a, b = _interval(row["gate_s"])
    if b <= a:
        raise ValueError("need positive nominal duration")
    trigger = timing[row["trigger"]] if "trigger" in row else {}
    if set(trigger) - {"delay_s", "rate", "source"}:
        raise ValueError("trigger accepts delay and rate only")
    for key, arm in bank.items():
        cal = arm["comb"]
        factors, dark = _comb_response(arm, row, references, detector["plane"], waves)
        tau, initial = _electronics(cal)
        response = dict(wavelengths_nm=waves, A_W=(abs(factors)**2).tolist(),
                        phase_rad=np.angle(factors).tolist(), plane=cal["plane"], source=cal["source"])
        pick = detector["contacts"][key]
        correction = timing[arm["calibration"]] if "calibration" in arm else {}
        gain = correction.get("scale", 1.)
        if gain < 0:
            raise ValueError("negative calibration scale")
        response["A_W"] = (np.asarray(response["A_W"])*gain).tolist()
        tau += correction.get("tau_shift_s", 0.)
        dark += correction.get("dark_shift_A", 0.)
        # Gates are programmed in local trigger time. The electrical
        # accumulator sums charges and uses one nominal integration period.
        lo, hi = _interval(pick.get("gate_s", row["gate_s"]))
        scale = trigger.get("rate", 1.)*correction.get("rate", 1.)
        delay = trigger.get("delay_s", 0.)+correction.get("delay_s", 0.)
        gates.append([scale*lo+delay, scale*hi+delay])
        contacts[key] = dict(response=response, dark_A=dark, tau_s=tau, initial_A=initial,
                             weight=pick["weight"], analyzers=pick["analyzers"])
    from .space_guide import _complex
    from .space_comb import _groups
    for j, (_, _, _, m) in enumerate(_groups(bench)):
        matrix = [_complex(c["analyzers"][j], (m,)) for c in contacts.values()]
        if np.linalg.norm(matrix, ord=2) > 1+1e-12:
            raise ValueError("contact projections duplicate optical power")
    measured = detect(bench=bench, history=result["history"], gates_s=gates, contacts=contacts)
    selected = {}
    q = 0.
    for i, (key, reading) in enumerate(measured["contacts"].items()):
        charge = reading["charge_C"][i]
        selected[key] = dict(reading, gate_s=gates[i], charge_C=[charge])
        q += reading["weight"]*charge
    return dict(current_A=q/(b-a), charge_C=q, contacts=selected)


def _comb_gate(result, model, row, references):
    """One calibrated, phase-locked optical path to a square-law detector."""
    from . import space_comb
    from .space_guide import _complex, _pairs
    bench = result["comb"]
    detector = row.get("detector", {})
    waves = [ch["wavelength_nm"] for ch in bench["comb"]]
    if ("reference" in row or "footprint" in row or "comb" not in model
            or set(detector) != {"analyzers", "plane"} or len(detector["analyzers"]) != len(waves)):
        raise ValueError("comb requires analyzers and a calibrated plane without added reference")
    factors, dark = _comb_response(model, row, references, detector["plane"], waves)
    scale = float(max(abs(factors)**2)) or 1.
    analyzers = []
    for i, (_, start, n, m) in enumerate(space_comb._groups(bench)):
        v = _complex(detector["analyzers"][i], (m,))
        if np.linalg.norm(v) > 1+1e-12 or result["linked"].intersection(range(start+n, start+n+m)):
            raise ValueError("require passive analyzers on unlinked collect modes")
        # gates takes the Hermitian projection. Pull out a common A/W
        # scale so that the effective optical analyzer remains passive.
        analyzers.append(_pairs(v*factors[i].conjugate()/np.sqrt(scale)))
    window = dict(gate_s=row["gate_s"], analyzers=analyzers)
    gate, = space_comb.gates(bench=bench, history=result["history"], windows=[window])
    a, b = gate["gate_s"]
    charge = gate["energy_J"]*scale+dark*(b-a)
    raw = dict(current_A=charge/(b-a), charge_C=charge, dark_C=dark*(b-a),
                response_sqrt_A_W=_pairs(factors),
                pair_C=(np.asarray(gate["pair_J"])*scale).tolist(),
                carrier_C=(np.asarray(gate["carrier_J"])*scale).tolist(),
                beat_C=gate["beat_J"]*scale, intervals=gate["intervals"])
    if "electronics" not in model["comb"]:
        return raw
    from .comb_meter import detect
    tau, initial = _electronics(model["comb"])
    response = dict(wavelengths_nm=waves, A_W=(abs(factors)**2).tolist(),
                    phase_rad=np.angle(factors).tolist(), plane=detector["plane"],
                    source=model["comb"]["source"])
    contact = dict(response=response, analyzers=detector["analyzers"], tau_s=tau,
                   initial_A=initial, dark_A=dark, weight=1.)
    measured = detect(bench=bench, history=result["history"], gates_s=[[a,b]],
                      contacts=dict(sensor=contact))
    filtered = measured["charge_C"][0]
    return dict(current_A=filtered/(b-a), charge_C=filtered, unfiltered=raw,
                final_A=measured["contacts"]["sensor"]["final_A"])


def _gate(result, model, row, references=None, details=None, timing=None):
    """Integrate right-endpoint currents, clipping both partial bins."""
    if result["status"] != "converged":
        raise ValueError("unresolved thermal trajectory")
    bank = "contacts" in model.get("comb", {})
    if ("trigger" in row or "jitter" in row) and not (bank and "comb" in result):
        raise ValueError("trigger requires a comb contact bank")
    if "comb" in result:
        gate = (_contacts(result, model, row, references or {}, timing or {}) if bank
                else _comb_gate(result, model, row, references or {}))
        if details is not None:
            details.setdefault(row["id"], []).append(gate)
        return gate["current_A"]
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
        charge += _read(model, rays, row, references)*overlap
    return float(charge/(stop-start))


def _grid(name, lot, calibration=None):
    if "axes" in lot:
        shifts = lot["axes"]
        if (not shifts or "axis" in lot or shifts.keys() != lot["knots"].keys()
                or any(not k.strip() for k in shifts)):
            raise ValueError("supply named axes with matching knots")
        labels = [["lot", name, k] for k in shifts]
        points = [lot["knots"][k] for k in shifts]
    else:
        shifts = {"axis": lot["axis"]}
        labels, points = [["lot", name]], [lot["knots"]]
    if any(term[0] not in ("bath_shift_K", "process")
           for terms in shifts.values() for term in terms):
        raise ValueError("only process and bath vary by batch")
    center = lot["center"]
    if calibration:
        axes = calibration["axes"]
        curves = calibration["references"]
        timing = calibration.get("timing", {})
        for key, device in timing.items():
            fields = set(device)-{"source"}
            if (not key.strip() or not device["source"].strip() or not fields or
                    fields - {"scale", "tau_shift_s", "dark_shift_A", "delay_s", "rate"}):
                raise ValueError("register a clock or contact with calibration source")
            film_instrument._array([device[k] for k in fields], (len(fields),))
        if (not (curves or timing) or axes.keys() != calibration["knots"].keys()
                or any(not key.strip() or key in shifts for key in axes)):
            raise ValueError("use distinct reference axis names and matching knots")
        for curve in curves.values():
            start, stop = _interval(curve["clock_s"])
            if start == stop or not curve["source"].strip():
                raise ValueError("give a complex reference source and clock span")
            film_instrument._array([curve[k] for k in ("re0", "im0", "re1", "im1")], (4,))
        for terms in axes.values():
            for field, curve, component, slope in terms:
                if field == "timing" and component != "source" and component in timing.get(curve, {}):
                    continue
                if (field != "references" or curve not in curves
                        or component not in ("re0", "im0", "re1", "im1")):
                    raise ValueError("unknown complex or timing calibration term")
        center = dict(center, references=curves, timing=timing)
        shifts = {**shifts, **axes}
        labels.extend(["reference", k] for k in axes)
        points.extend(calibration["knots"][k] for k in axes)
    for knots in points:
        values = film_instrument._array(knots, (len(knots),))
        if (len(values) < 2 or not np.all(np.diff(values) > 0)
                or values[0] != -1 or values[-1] != 1):
            raise ValueError("use increasing process knots spanning [-1,1]")
    return dict(center=center, shifts=shifts, labels=labels, points=points,
                count=factorial(len(points))*prod(len(k)-1 for k in points))


def _mesh(grid):
    """Freudenthal simplices: walk from the low to the high corner in each order."""
    points = grid["points"]
    nodes = list(product(*points))
    indices = {x: i for i, x in enumerate(nodes)}
    simplices = []
    for box in product(*(range(len(k)-1) for k in points)):
        for order in permutations(range(len(points))):
            x = [k[i] for k, i in zip(points, box)]
            path = [indices[tuple(x)]]
            for j in order:
                x[j] = points[j][box[j]+1]
                path.append(indices[tuple(x)])
            simplices.append(dict(vertices=path, order=order))
    grid.update(nodes=nodes, simplices=simplices)


def _table(grid, rows, models, exposures):
    samples = {r["id"]: [] for r in rows}
    residuals, details = {}, {}
    nodes = np.asarray(grid["nodes"])
    vertices = [s["vertices"] for s in grid["simplices"]]
    # Calibration axes vary fastest. Reuse the last optical trajectory
    # across receiver-only changes without retaining a whole grid of fields.
    prior = None
    process_dim = sum(label[0] == "lot" for label in grid["labels"])
    for x in np.vstack([nodes, nodes[vertices].mean(axis=1)]):
        scenario = film_array._affine(grid["center"], grid["shifts"], x)
        references = scenario.pop("references", {})
        timing = scenario.pop("timing", {})
        if any(d.get("rate", 1.) <= 0 for d in timing.values()):
            raise ValueError("clock rate must stay positive")
        process = tuple(x[:process_dim])
        if process != prior:
            cache = {}
            prior = process
        for row in rows:
            if row["split"] == "anchor":
                model = models[row["receiver"]]
                value = (_comb_anchor(model, row, references) if "projected_sqrt_W" in row["signal"]
                         else _read(model, [row["signal"]], row, references))
                samples[row["id"]].append(value)
                continue
            e = row["exposure"]
            if e not in cache:
                cache[e] = _trajectory(exposures[e], scenario)
                if "linked" in cache[e]:
                    residuals.setdefault(e, []).append(max(h["residual"] for h in cache[e]["history"]))
            samples[row["id"]].append(_gate(cache[e], models[row["receiver"]], row, references, details, timing))
    tables = {}
    for row in rows:
        values = np.array(samples[row["id"]])
        endpoints = values[:len(nodes)]
        mismatch = values[len(nodes):]-endpoints[vertices].mean(axis=1)
        tables[row["id"]] = dict(current_A=endpoints.tolist(), midpoint_delta_A=mismatch.tolist(),
                                 within_allowance=bool(np.all(abs(mismatch) <= row["error_A"])))
        if row["id"] in details:
            tables[row["id"]]["comb_nodes"] = details[row["id"]][:len(nodes)]
            tables[row["id"]]["comb_response"] = models[row["receiver"]]["comb"]
        if row.get("exposure") in residuals:
            tables[row["id"]]["max_feedback_residual_sqrt_W"] = max(residuals[row["exposure"]])
    return tables


def _interpolate(grid, i, forms, one, constraints, rows, tables, currents):
    simplex = grid["simplices"][i]
    path = simplex["vertices"]
    low, high = (grid["nodes"][j] for j in (path[0], path[-1]))
    previous = one
    for row in rows:
        key = row["id"]
        currents[key] = tables[key]["current_A"][path[0]]*one
    for j, a, b in zip(simplex["order"], path, path[1:]):
        x = forms[tuple(grid["labels"][j])]
        u = (x-low[j]*one)/(high[j]-low[j])
        constraints.append(u-previous)
        previous = u
        for row in rows:
            key = row["id"]
            samples = tables[key]["current_A"]
            currents[key] += (samples[b]-samples[a])*u
    constraints.append(-previous)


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


def _trials(hypotheses, probes, forms, one):
    if not probes:
        return {}
    if len(hypotheses) < 2:
        raise ValueError("compare at least two hypotheses")
    trials = {}
    for name, spec in hypotheses.items():
        if not name.strip() or not 0 < spec["weight"] < np.inf or not spec["bounds"]:
            raise ValueError("give each hypothesis bounds and a positive finite weight")
        constraints = []
        for label, pair in spec["bounds"]:
            a, b = _interval(pair)
            x = forms[tuple(label)]
            constraints.extend([a*one-x, x-b*one])
        trials[name] = dict(weight=spec["weight"], constraints=constraints,
                            ranges={p["id"]: [] for p in probes})
    return trials


def _rank(trials, probes, tables, records):
    """Expected disjoint raw supports for two different weighted hypotheses."""
    active = [k for k, t in trials.items() if t["ranges"][probes[0]["id"]]]
    pairs = list(combinations(active, 2))
    weights = [trials[a]["weight"]*trials[b]["weight"] for a, b in pairs]
    total = sum(weights)
    if pairs and (not 0 < total < np.inf or min(weights) <= 0):
        raise ValueError("rescale hypothesis weights")
    training_ok = all(tables[r["id"]]["within_allowance"] for r in records if r["split"] in ("hot", "anchor"))
    scores = []
    for p in probes:
        key = p["id"]
        supports = {k: trials[k]["ranges"][key] for k in active}
        separated = []
        for i, (a, b) in enumerate(pairs):
            if all(x > v or y < u for x, y in supports[a] for u, v in supports[b]):
                separated.append(i)
        valid = training_ok and tables[key]["within_allowance"] and bool(pairs)
        scores.append(dict(id=key, by_hypothesis_A=supports,
                           separated=[list(pairs[i]) for i in separated],
                           score=sum(weights[i] for i in separated)/total if valid else None))
    eligible = [s for s in scores if s["score"] is not None and s["score"] > 0]
    best = max((s["score"] for s in eligible), default=None)
    return dict(infeasible=[k for k in trials if k not in active], scores=scores,
                recommended=[s["id"] for s in eligible if s["score"] == best])


def solve(*, models, lots, meters, exposures, records, max_cells, hypotheses=None, calibration=None, contrasts=None):
    """Joint standards and witnesses, followed by frozen blind and system bands."""
    return _solve(models=models, lots=lots, meters=meters, exposures=exposures, records=records,
                  max_cells=max_cells, hypotheses=hypotheses, calibration=calibration, contrasts=contrasts, cache={})


def _solve(*, models, lots, meters, exposures, records, max_cells, cache, hypotheses=None, calibration=None, contrasts=None):
    """Cache node responses only within a fixed study and predeclared clocks."""
    if (not lots or not meters or models.keys() != meters.keys()
            or type(max_cells) is not int or max_cells < 1):
        raise ValueError("need batches, matching receivers and a positive cell budget")
    calibrated = {r["lot"] for r in records if "transfer" in r.get("reference", {})}
    if calibrated and not calibration:
        raise ValueError("supply a calibration for complex transfer rows")
    grids = {name: _grid(name, lot, calibration)
             for name, lot in lots.items()}
    size = prod(g["count"] for g in grids.values())
    if size > max_cells:
        raise ValueError("joint process grid exceeds max_cells")
    used = {obs["id"].strip() for model in models.values() for obs in model["observations"]}
    acquisitions = {obs.get("acquisition", obs["id"]).strip()
                    for model in models.values() for obs in model["observations"]}
    probes = [r for r in records if r["split"] == "probe"]
    if bool(probes) != bool(hypotheses):
        raise ValueError("supply both probes and weighted hypotheses")
    roles = {}
    groups = {k: [] for k in lots}
    for row in records:
        name, split = row["id"], row["split"]
        if (not name.strip() or name != name.strip() or name in used
                or split not in ("standard", "anchor", "hot", "blind", "system", "probe")
                or not row["source"].strip() or row["kind"] not in ("synthetic", "measured", "target")
                or (split in ("system", "probe")) != (row["kind"] == "target")
                or not 0 <= row["error_A"] < np.inf):
            raise ValueError("check record identity, role, provenance and error budget")
        if "jitter" in row and (split in ("anchor","standard") or "trigger" not in row
                or any(arm.get("calibration")==row["trigger"]
                       for arm in models[row["receiver"]].get("comb",{}).get("contacts",{}).values())):
            raise ValueError("jitter requires a distinct trigger on a gated record")
        used.add(name)
        if split not in ("system", "probe"):
            acquisition = row.get("acquisition", name)
            if (not acquisition.strip() or acquisition.strip() in acquisitions
                    or (row["kind"] == "measured" and
                        ("acquisition" not in row or not row.get("permission", "").strip()))):
                raise ValueError("use distinct acquisitions and document measurement permissions")
            acquisitions.add(acquisition.strip())
        if split == "probe":
            if "interval_A" in row or not 0 <= row["half_width_A"] < np.inf:
                raise ValueError("use proposed raw half width without observed values")
        else:
            _interval(row["interval_A"])
        if split == "standard":
            if "reference" in row or not np.isfinite(row["reference_A"]):
                raise ValueError("need a reference current")
        else:
            if split == "anchor":
                projected = "projected_sqrt_W" in row["signal"]
                if ("exposure" in row or projected == ("reference" in row)
                        or not projected and row["signal"]["plane"] != row["reference"]["plane"]):
                    raise ValueError("use a matched optical standard at the reference plane")
            groups[row["lot"]].append(row)
            if split in ("hot", "blind") and roles.setdefault(row["exposure"], split) != split:
                raise ValueError("separate hot and blind exposure keys")
    if (not all(groups.values()) or not any(r["split"] == "hot" for r in records)
            or not any(r["split"] == "system" for r in records)):
        raise ValueError("register every lot and include hot and system readings")

    # Each receiver has independent affine drift, specified at its clock endpoints.
    # All forms start with a constant coefficient, then one normalized variable per axis.
    # One coordinate per shared complex drift, even across distinct lot meshes.
    labels = [list(k) for k in dict.fromkeys(tuple(label) for g in grids.values() for label in g["labels"])]
    bounds = [[-1., 1.] for _ in labels]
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
    for name, grid in grids.items():
        _mesh(grid)
        missing = [r for r in groups[name] if r["id"] not in cache]
        if missing:
            cache.update(_table(grid, missing, models, exposures))
        tables.update({r["id"]: cache[r["id"]] for r in groups[name]})

    trials = _trials(hypotheses, probes, forms, one)
    cells = []
    parameters = []
    predictions = {r["id"]: [] for r in records if r["split"] in ("blind", "system")}
    systems = {r["id"]:r for r in records if r["split"] == "system"}
    comparisons = {}
    for name, weights in (contrasts or {}).items():
        if (not name.strip() or not weights or not weights.keys() <= systems.keys()
                or len({(systems[k]["receiver"], systems[k]["clock_s"]) for k in weights}) != 1):
            raise ValueError("contrast needs system rows on the same meter and clock")
        film_instrument._array(list(weights.values()), (len(weights),))
        comparisons[name] = dict(weights=weights, by_cell_C=[], nominal_by_cell_C=[])
    joint = {role: dict(ids=[r["id"] for r in records if r["split"] == role], cells=[])
             for role in ("system", "blind")}
    for indices in product(*(range(g["count"]) for g in grids.values())):
        constraints = [sign*axis-one for axis in axes for sign in (-1, 1)]
        currents = {}
        for (name, grid), i in zip(grids.items(), indices):
            _interpolate(grid, i, forms, one, constraints, groups[name], tables, currents)
        for row in records:
            if row["split"] in ("blind", "system", "probe"):
                continue
            key = row["id"]
            current = row["reference_A"]*one if row["split"] == "standard" else currents[key]
            g, offset = drifts[key]
            lo, hi = row["interval_A"]
            pad = row["error_A"]*one
            constraints.extend([lo*g+offset-current-pad, current-pad-hi*g-offset])
        if _optimize(constraints, one, one) is None:
            continue
        for trial in trials.values():
            region = constraints + trial["constraints"]
            if _optimize(region, one, one) is not None:
                for row in probes:
                    key = row["id"]
                    g, offset = drifts[key]
                    pad = row["error_A"]*one+row["half_width_A"]*g
                    signal = currents[key]-offset
                    trial["ranges"][key].append([_optimize(region, signal-pad, g)[0],
                                                 _optimize(region, signal+pad, g)[1]])
        # Check simultaneous interval intersection without conditioning the
        # posterior, planning or one role on the other. Each pad is independent.
        for check in joint.values():
            if not check["ids"]:
                continue
            region = constraints.copy()
            for r in records:
                key = r["id"]
                if key in check["ids"]:
                    g, offset = drifts[key]
                    signal = currents[key]-offset
                    lo, hi = r["interval_A"]
                    pad = r["error_A"]*one
                    region.extend([lo*g-signal-pad, signal-pad-hi*g])
            if _optimize(region, one, one) is not None:
                check["cells"].append(len(cells))
        for comparison in comparisons.values():
            # Keep the common denominator. Summing separate hulls would lose
            # cancellation of offset and shared fabrication uncertainty.
            signal = np.zeros_like(one)
            pad = 0.
            for key, weight in comparison["weights"].items():
                row = systems[key]
                a, b = row["gate_s"]
                g, offset = drifts[key]
                factor = weight*(b-a)
                signal += factor*(currents[key]-offset)
                pad += abs(factor)*row["error_A"]
            comparison["nominal_by_cell_C"].append(_optimize(constraints,signal,g))
            comparison["by_cell_C"].append([_optimize(constraints,signal-pad*one,g)[0],
                                            _optimize(constraints,signal+pad*one,g)[1]])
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
    if calibration:
        report["calibration"] = calibration
    report["meshes"] = {name: dict(labels=g["labels"], nodes=[list(x) for x in g["nodes"]],
                                   simplices=[s["vertices"] for s in g["simplices"]])
                        for name, g in grids.items()}
    if probes:
        report["followup"] = _rank(trials, probes, tables, records)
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
    if comparisons:
        for comparison in comparisons.values():
            comparison.update(charge_C=hull(comparison["by_cell_C"]),
                              nominal_C=hull(comparison["nominal_by_cell_C"]))
        report["contrasts"] = comparisons
    report["joint"] = {}
    for role, check in joint.items():
        if check["ids"]:
            inside = all(bands[k]["check"] == "inside" for k in check["ids"])
            check["check"] = "inside" if inside else "overlap" if check["cells"] else "outside"
            report["joint"][role] = check
    return dict(report, status="midpoint_mismatch" if report["midpoint_failures"] else "conditional",
                bands=bands)



def joint_jitter(*, report, gates, weights, limits_C, max_pairs, additional=(), observations=()):
    """Bound simultaneous charge tests over couplings of fixed gate marginals."""
    from math import prod
    from scipy.sparse import csr_matrix
    records = {r["id"]:r for r in report["records"]}
    size = len(gates)
    if (size<2 or len(set(gates))!=size or type(max_pairs)!=int or max_pairs<1
            or any(k not in records or records[k]["split"] not in ("system","blind")
                   or "jitter" not in records[k] for k in gates)
            or len({records[k]["lot"] for k in gates})!=1):
        raise ValueError("select distinct jittered system or blind gates in one lot")
    tests = []
    for rule in [dict(weights=weights,limits_C=limits_C),*additional]:
        w = film_instrument._array(rule["weights"],(size,))
        if not any(w) or set(rule)!={"weights","limits_C"}:
            raise ValueError("use nonzero charge contrasts and limits")
        tests.append((w,*_interval(rule["limits_C"])))
    lot = records[gates[0]]["lot"]
    mesh = report["meshes"][lot]
    columns = [report["tables"][k]["comb_nodes"] for k in gates]
    if not mesh["nodes"] or any(len(col)!=len(mesh["nodes"]) for col in columns):
        raise ValueError("incomplete gate table")
    output = dict(gates=gates,weights=weights,limits_C=limits_C,lot=lot,labels=mesh["labels"],
                  study_status=report["status"],nodes=[])
    if additional:
        output["additional"] = additional
    laws = [records[k]["jitter"] for k in gates]
    probabilities = []
    for law in laws:
        n = len(law["offsets_s"])
        p = film_instrument._array(law["probabilities"],(n,))
        if not n or min(p)<=0 or abs(p.sum()-1)>1e-12:
            raise ValueError("invalid marginal probabilities")
        probabilities.append(p/p.sum())
    shape = [len(p) for p in probabilities]
    count = prod(shape)
    if count>max_pairs:
        return dict(output,status="unresolved_budget",pairs_per_node=count)
    # Mixed radix indices avoid NumPy's limit on the rank of a tensor.
    cols = np.arange(count)
    stride = count
    indices = []
    independent = np.ones(count)
    for p in probabilities:
        stride //= len(p)
        idx = cols//stride%len(p)
        indices.append(idx)
        independent *= p[idx]
    rows = np.concatenate([idx+base for idx,base in zip(indices,np.cumsum([0]+shape))])
    masses = np.concatenate(probabilities)
    constraints = csr_matrix((np.ones(len(rows)),(rows,np.tile(cols,size))),
                             shape=(len(masses),count))

    # Fixed marginals make Pearson correlation linear in the joint masses.
    features, bounds = [], []
    for obs in observations:
        left,right = obs["gates"]
        if (left==right or not {left,right}<=set(gates) or not obs["source"].strip()
                or obs["kind"] not in ("synthetic","measured")):
            raise ValueError("identify distinct gates, source and kind of paired observation")
        pair = [gates.index(k) for k in (left,right)]
        times = [film_instrument._array(laws[i]["offsets_s"],(shape[i],)) for i in pair]
        fields = set(obs)-{"gates","source","kind"}
        if fields=={"rho"}:
            lo,hi = _interval(obs["rho"])
            if lo < -1 or hi > 1:
                raise ValueError("Pearson interval must lie in [-1,1]")
            z = []
            for i,t in zip(pair,times):
                if t.min()==t.max():
                    raise ValueError("constant offsets have undefined correlation")
                x = (t-t.min())/(t.max()-t.min())
                x -= x@probabilities[i]
                z.append((x/np.sqrt((x*x)@probabilities[i]))[indices[i]])
            feature = z[0]*z[1]
        elif fields=={"lag_s","probability"}:
            lo,hi = _interval(obs["probability"])
            if lo<0 or hi>1:
                raise ValueError("lag probability must lie in [0,1]")
            a,b = _interval(obs["lag_s"])
            lag = times[1][indices[pair[1]]]-times[0][indices[pair[0]]]
            feature = ((lag>=a)&(lag<=b)).astype(float)
        else:
            raise ValueError("supply rho or lag_s with probability")
        if not np.isfinite(feature).all():
            raise ValueError("unresolved offset scale")
        features.append(feature)
        bounds.append([lo,hi])

    options = dict(A_eq=constraints,b_eq=masses,method="highs")
    if features:
        output["observations"] = observations
        matrix = np.stack(features)
        low,high = np.array(bounds).T
        A = np.concatenate((matrix,-matrix))
        b = np.concatenate((high,-low))
        options.update(A_ub=A,b_ub=b)
        feasible = linprog(np.zeros(count),**options)
        if not feasible.success:
            return dict(output,status="inconsistent_observations" if feasible.status==2
                        else "unresolved_numerical")

    def extreme(event,sign):
        objective = sign*event
        opt = linprog(objective,**options)
        if not opt.success:
            return None
        residual = max(abs(constraints@opt.x-masses))
        dual = opt.eqlin.marginals
        # A uniform shift on one marginal repairs a small dual violation.
        reduced = constraints.T@dual-objective
        value = masses@dual
        extra = {}
        if features:
            prices = np.minimum(opt.ineqlin.marginals,0.)
            reduced += A.T@prices
            value += b@prices
            error = max(0.,float(np.max(A@opt.x-b)))
            if error>1e-10:
                return None
            extra.update(observed=(matrix@opt.x).tolist(),max_observation_error=error)
        violation = max(0.,float(np.max(reduced)))
        gap = abs(float(opt.fun-value+violation))
        if residual>1e-10 or min(opt.x)<0 or gap>1e-10:
            return None
        return dict(probability=float(event@opt.x),max_mass_error=float(residual),
                    **extra,dual_gap=gap,coupling=[[*[int(idx[i]) for idx in indices],float(opt.x[i])]
                                          for i in np.flatnonzero(opt.x)])

    shared = all(law["offsets_s"]==laws[0]["offsets_s"] and np.array_equal(p,probabilities[0])
                 for law,p in zip(laws,probabilities))
    for node,*entries in zip(mesh["nodes"],*columns):
        if [a["jitter"] for a in entries]!=laws:
            raise ValueError("inconsistent node histogram")
        values = [film_instrument._array([s["charge_C"] for s in d["samples"]],(n,))
                  for d,n in zip(entries,shape)]
        event = np.ones(count,bool)
        for w,lo,hi in tests:
            value = sum(c*x[idx] for c,x,idx in zip(w,values,indices))
            if not np.isfinite(value).all():
                raise ValueError("nonfinite contrast")
            event &= (lo<=value)&(value<=hi)
        event = event.astype(float)
        row = dict(node=node,minimum=extreme(event,1),
                   maximum=extreme(event,-1))
        if not features or np.max(A@independent-b)<=1e-10:
            row["independent"] = float(independent@event)
        if shared:
            diagonal = np.arange(shape[0])*((count-1)//(shape[0]-1) if count>1 else 1)
            if not features or np.max(A[:,diagonal]@probabilities[0]-b)<=1e-10:
                row["shared_offset"] = float(probabilities[0]@event[diagonal])
        output["nodes"].append(row)
    ok = all(r["minimum"] and r["maximum"] for r in output["nodes"])
    return dict(output,status="computed" if ok else "unresolved_numerical")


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


def axes_example():
    """Joint thickness/index alternatives observed by coherent reference steps."""
    job = example()
    lot = job["lots"]["A"]
    lot["center"]["process"]["batch"]["delta_n"] = 0.
    lot["axes"] = dict(thickness=lot.pop("axis"), index=[["process", "batch", "delta_n", .02]])
    lot["knots"] = dict(thickness=[-1., -.5, 0., .5, 1.], index=[-1., 0., 1.])
    job["max_cells"] = 32
    job["hypotheses"] = {name: dict(weight=weight, bounds=[[["lot", "A", "index"], bounds]])
                         for name, weight, bounds in (("low", 1, [-1., -.8]),
                                                     ("center", 2, [-.1, .1]),
                                                     ("high", 3, [.8, 1.]))}
    for name, z in (("direct", [0., 0.]), ("real", [.02, 0.]), ("imag", [0., .02])):
        job["records"].append(dict(id=name, split="probe", lot="A", receiver="T", clock_s=85.,
                                   exposure="coupon", gate_s=[0., 6e-6], footprint=["left"],
                                   kind="target", source="synthetic phase steps", error_A=2e-6,
                                   half_width_A=1e-6,
                                   reference=dict(plane="rear", source="synthetic reference",
                                                  wavelength_nm=600, angle_deg=0,
                                                  sp_sqrt_W=[z, [0., 0.]])))
    return job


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
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--example", action="store_true")
    group.add_argument("--axes", action="store_true")
    args = parser.parse_args()
    result = axes_example() if args.axes else example() if args.example else solve(**json.load(sys.stdin))
    print(json.dumps(result, allow_nan=False))
