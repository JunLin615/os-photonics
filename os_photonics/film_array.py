"""Laterally coupled coating patches and hot-state transfer tests."""
import argparse
import json
import sys
from math import isfinite, pi, remainder

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import film_feedback as ff
from . import film_instrument, film_tensor


def _network(cells, parts, patches, conduction, lateral_W_mK, edges, storage=None):
    """Condense the through-plane Green blocks with a lateral graph Laplacian."""
    n = len(cells)
    k = film_instrument._array(lateral_W_mK, (cells[-1][0]+1,))
    if np.any(k < 0):
        raise ValueError("expected nonnegative in-plane conductivities")
    thickness = {}
    blocks, fractions = [], []
    starts = {}
    for name, patch in patches.items():
        if not name.strip() or set(patch) != {"area_m2", "states"}:
            raise ValueError("supply a named area and states per patch")
        starts[name] = len(blocks)*n
        thickness[name] = np.array([p["thickness_nm"]*1e-9 for p in parts[name]])
        response = ff._response(cells, parts[name], area_m2=patch["area_m2"], **conduction)
        blocks.append(np.asarray(response["resistance_K_W"]))
        fractions.append(np.asarray(response["face_fractions"]))
    pairs, conductance, seen = [], [], set()
    for a, b, width_m, distance_m in edges:
        pair = frozenset([a, b])
        if (a not in starts or b not in starts or a == b or pair in seen
                or not 0 < width_m < np.inf or not 0 < distance_m < np.inf):
            raise ValueError("use distinct adjacent patches, positive width and distance")
        seen.add(pair)
        pairs.extend((starts[a]+j, starts[b]+j) for j in range(n))
        # Two half distances in series along corresponding material slices.
        d = 2/(1/thickness[a]+1/thickness[b])
        conductance.extend(k[[i for i, j in cells]]*d*(width_m/distance_m))
    size = n*len(blocks)
    m = len(pairs)
    incidence = sparse.csr_matrix((np.tile([1., -1.], m), np.asarray(pairs, int).ravel(),
                                   np.arange(0, 2*m+1, 2)), shape=(m, size))
    g = np.asarray(conductance)
    laplacian = incidence.T @ incidence.multiply(g[:, None])
    resistance = sparse.block_diag(blocks, format="csr")
    # q = absorbed - L @ rise. Each axial block sees this net source.
    system = sparse.eye(size) + resistance @ laplacian
    if storage is not None:
        system += resistance @ sparse.diags(storage.ravel())
    factor = splu(system.tocsc())

    cooling = sparse.block_diag(fractions, format="csr")

    def target(power, prior):
        source = power if storage is None else power + storage*prior
        rise = factor.solve(resistance @ source.ravel())
        flow = g*(incidence @ rise)
        net = power.ravel() - incidence.T @ flow
        stored = np.zeros_like(power) if storage is None else storage*(rise.reshape(power.shape)-prior)
        faces = cooling @ (net-stored.ravel())
        return rise.reshape(power.shape), flow.reshape(-1, n), faces.reshape(-1, 2), stored

    return target


def solve(*, layers, patches, conduction, lateral_W_mK, edges, reference_K,
          valid_K, tolerance_K, max_steps, process=None, bath_shift_K=0., relaxation=1., transient=None,
          patch_groups=None):
    """Iterate tensor film absorption in registered patches at a shared bath."""
    low, high = valid_K
    bath = reference_K + bath_shift_K
    if (not layers or not patches or type(max_steps) is not int or max_steps < 1
            or not 0 < low <= reference_K <= high < np.inf
            or not low <= bath <= high or not 0 < tolerance_K < np.inf
            or not 0 < relaxation <= 1):
        raise ValueError("check reference, bath, domain and iteration controls")
    groups = {} if patch_groups is None else patch_groups
    known = {layer["group"] for layer in layers if "group" in layer}
    if not groups.keys() <= patches.keys() or any(not g.keys() <= known for g in groups.values()):
        raise ValueError("use registered patches and layer groups")
    parts = {}
    for name in patches:
        local = dict(process or {})
        for group, alias in groups.get(name, {}).items():
            if alias not in local:
                raise ValueError("missing local process group")
            local[group] = process[alias]
        cells, parts[name] = zip(*ff._segments(layers, local))
    network = cells, parts, patches, conduction, lateral_W_mK, edges
    for patch in patches.values():
        for state in patch["states"]:
            if (set(state) != {"angle_deg", "wavelength_nm", "incident"}
                    or np.ndim(state["angle_deg"]) or np.ndim(state["wavelength_nm"])):
                raise ValueError("use discrete illumination states")
    t = np.full((len(patches), len(cells)), bath, float)
    def advance(target, illumination, previous):
        return _advance(target, illumination, previous, parts, cells, edges, reference_K, bath,
                        low, high, max_steps, tolerance_K, relaxation, transient is not None)

    if transient is None:
        return advance(_network(*network), patches, t)
    frames = transient["frames"]
    c = film_instrument._array(transient["capacity_J_m3K"], (len(layers),))
    if not frames or np.any(c <= 0) or set(transient)-{"frames", "capacity_J_m3K", "initial_K"}:
        raise ValueError("use positive volumetric heat capacities and a nonempty schedule")
    if "initial_K" in transient:
        initial = transient["initial_K"]
        if initial.keys() != patches.keys():
            raise ValueError("supply initial temperatures for all patches")
        t = film_instrument._array([initial[name] for name in patches], t.shape)
        if np.any((t < low) | (t > high)):
            raise ValueError("initial temperature outside domain")
    heat_capacity = np.array([[patch["area_m2"]*c[i]*p["thickness_nm"]*1e-9
                               for (i, j), p in zip(cells, parts[name])]
                              for name, patch in patches.items()])
    history = []
    time = 0.
    for frame in frames:
        dt, count, scale = frame["step_s"], frame["steps"], frame["power_scale"]
        if (set(frame) != {"step_s", "steps", "power_scale"} or not 0 < dt < np.inf
                or type(count) is not int or count <= 0 or scale.keys() != patches.keys()
                or any(not 0 <= x < np.inf for x in scale.values())):
            raise ValueError("positive step and count with nonnegative power per patch")
        illumination = {
            name: dict(p, states=[dict(state, incident=(np.asarray(state["incident"])
                                   *np.sqrt(scale[name])).tolist()) for state in p["states"]])
            for name, p in patches.items()}
        target = _network(*network, storage=heat_capacity/dt)
        for _ in range(count):
            result = advance(target, illumination, t)
            time += dt
            history.append(dict(result, time_s=time, step_s=dt))
            if result["status"] != "converged":
                return dict(result, history=history)
            t = np.array([x["target_K"] for x in result["patches"].values()])
    return dict(result, history=history)


def _advance(target, patches, previous, parts, cells, edges, reference_K, bath,
             low, high, max_steps, tolerance_K, relaxation, dynamic):
    t = previous.copy()
    residuals = []
    status = "unresolved"
    for step in range(max_steps):
        power = np.zeros_like(t)
        fields = {}
        for i, (name, patch) in enumerate(patches.items()):
            fields[name] = []
            for state in patch["states"]:
                hot = [ff._hot(part, temp-reference_K, state["wavelength_nm"])
                       for part, temp in zip(parts[name], t[i])]
                optical = film_tensor.solve(hot, **state)
                power[i] += optical["layer_W"]
                fields[name].append(dict(state, outgoing=optical["outgoing"],
                                         slice_W=optical["layer_W"],
                                         balance_W=optical["balance_W"]))
        rise, flow, faces, stored = target(power, previous-bath)
        goal = bath + rise
        delta = goal-t
        residual = float(np.max(abs(delta)))
        if not isfinite(residual):
            raise ArithmeticError("nonfinite thermal response")
        residuals.append(residual)
        if np.any(goal < low) or np.any(goal > high):
            status = "outside_domain"
            break
        if residual <= tolerance_K:
            status = "converged"
            break
        if step+1 < max_steps:
            t += relaxation*delta
    return dict(status=status, bath_K=bath, cells=[list(c) for c in cells],
                patches={name: dict(temperature_K=t[i].tolist(), target_K=goal[i].tolist(),
                                    slice_W=power[i].tolist(), face_W=faces[i].tolist(),
                                    fields=fields[name],
                                    **(dict(storage_W=stored[i].tolist()) if dynamic else {}))
                         for i, name in enumerate(patches)},
                edges=edges, edge_slice_W=flow.tolist(), residuals_K=residuals,
                balance_W=float(power.sum()-faces.sum()-stored.sum()))


def _read(result, setup, model, drift):
    if result["status"] != "converged":
        return dict(status=result["status"])
    if "step" in setup:
        result = result["history"][setup["step"]]
    start = {"reflection": 0, "transmission": 2}[model["port"]]
    # Coherent pickoffs are separate. Sum the intensity receiver's
    # full footprint incoherently, applying the dark current only once.
    rays = []
    for name in setup["footprint"]:
        for field in result["patches"][name]["fields"]:
            rays.append(dict(wavelength_nm=field["wavelength_nm"], angle_deg=field["angle_deg"],
                             sp_sqrt_W=field["outgoing"][start:start+2]))
    readout = film_instrument.read(model, rays)
    if readout["current_A"] is None:
        return readout
    if "references" in setup:
        readings = {}
        for key, ref in setup["references"].items():
            field = result["patches"][ref["patch"]]["fields"][ref["state"]]
            z = [complex(*x) for x in field["outgoing"][start:start+2]]
            oscillator = [complex(*x) for x in ref["jones"]]
            overlap = np.vdot(oscillator, z)*np.exp(1j*drift["bias_rad"])
            readings[key] = [float(overlap.real), float(overlap.imag)]
        return dict(status="covered", complex_sqrt_W=readings,
                    current_A=readout["current_A"]*drift["gain"]+drift["offset_A"],
                    sigma_A=readout["calibration_sigma_A"]*drift["gain"])
    phase = setup["phase"]
    field = result["patches"][phase["patch"]]["fields"][phase["state"]]
    z = complex(*field["outgoing"][start+"sp".index(phase["component"])])
    angle = None
    if abs(z)**2 > phase["floor_W"]:
        angle = remainder(float(np.angle(z))-phase["reference_rad"]+drift["bias_rad"], 2*pi)
    return dict(status="covered", phase_rad=angle, phase_power_W=abs(z)**2,
                current_A=readout["current_A"]*drift["gain"]+drift["offset_A"],
                sigma_A=readout["calibration_sigma_A"]*drift["gain"])


def _compare(prediction, limits, margin):
    if prediction["status"] != "covered":
        return "unknown"
    value = prediction["current_A"]
    pad = margin*prediction["sigma_A"]
    a, b = limits["interval_A"]
    if value+pad < a or value-pad > b:
        return "outside"
    if "complex_sqrt_W" in prediction:
        for k, pair in prediction["complex_sqrt_W"].items():
            disk = limits["disks"][k]
            if abs(complex(*pair)-complex(*disk["center_sqrt_W"])) > disk["radius_sqrt_W"]:
                return "outside"
        return "inside" if a <= value-pad and value+pad <= b else "overlap"
    phase = prediction["phase_rad"]
    if phase is None:
        return "unknown"
    if abs(remainder(phase-limits["center_rad"], 2*pi)) > limits["radius_rad"]:
        return "outside"
    return "inside" if a <= value-pad and value+pad <= b else "overlap"


def _predict(k, scenario, thermal, readings, setups, models, exposures):
    if k not in readings:
        spec = setups[k]
        e, r = spec["exposure"], spec["receiver"]
        if e not in thermal:
            thermal[e] = solve(**exposures[e], process=scenario["process"],
                               bath_shift_K=scenario["bath_shift_K"])
        readings[k] = _read(thermal[e], spec, models[r], scenario["drifts"][r])
    return readings[k]


def screen(*, models, scenarios, exposures, setups, observations, requirements, sigma_margin=0.):
    """Screen paired process, bath and instrument alternatives on hot data alone."""
    if not scenarios or not requirements or not 0 <= sigma_margin < np.inf:
        raise ValueError("need scenarios, requirements and a nonnegative margin")
    for scenario in scenarios.values():
        if (set(scenario) != {"process", "bath_shift_K", "drifts"}
                or set(scenario["drifts"]) != set(models)):
            raise ValueError("pair a process and bath shift with all receiver drifts")
        for d in scenario["drifts"].values():
            if (set(d) != {"gain", "offset_A", "bias_rad"} or d["gain"] <= 0
                    or not all(map(isfinite, d.values()))):
                raise ValueError("invalid joint drift")
    for s in setups.values():
        patches = exposures[s["exposure"]]["patches"]
        footprint = s["footprint"]
        if (s["receiver"] not in models or len(set(footprint)) != len(footprint)
                or not set(footprint) <= patches.keys() or ("phase" in s) == ("references" in s)):
            raise ValueError("register distinct patches and one coherent readout type")
        if "step" in s:
            frames = exposures[s["exposure"]]["transient"]["frames"]
            if type(s["step"]) is not int or not 0 <= s["step"] < sum(f["steps"] for f in frames):
                raise ValueError("expected zero-based step endpoint")
        refs = s.get("references", {"phase": s.get("phase")})
        if not refs:
            raise ValueError("need at least one coherent reference")
        for ref in refs.values():
            if (ref["patch"] not in footprint or type(ref["state"]) is not int
                    or not 0 <= ref["state"] < len(patches[ref["patch"]]["states"])):
                raise ValueError("register coherent channel within the footprint")
            if "phase" in s:
                if (ref["component"] not in ("s", "p") or not isfinite(ref["reference_rad"])
                        or not 0 <= ref["floor_W"] < np.inf):
                    raise ValueError("invalid phase pickoff")
            else:
                vec = film_instrument._array(ref["jones"], (2, 2))
                if abs(np.linalg.norm(vec)-1) > 1e-12:
                    raise ValueError("use a unit Jones reference")
    used = {row["id"].strip() for m in models.values() for row in m["observations"]}
    split = {"hot": {}, "blind": {}, "system": requirements}
    roles = {}
    for obs in observations:
        name, role = obs["id"].strip(), obs["split"]
        e = setups[obs["setup"]]["exposure"]
        if (not name or name in used or role not in ("hot", "blind")
                or roles.setdefault(e, role) != role or not obs["source"].strip()
                or obs["kind"] not in ("synthetic", "measured")):
            raise ValueError("separate hot calibration and blind exposures, label unique records")
        used.add(name)
        split[role][name] = obs
    if not split["hot"]:
        raise ValueError("need hot calibration data")
    for rows in split.values():
        for row in rows.values():
            a, b = row["interval_A"]
            spec = setups[row["setup"]]
            if not -np.inf < a <= b < np.inf:
                raise ValueError("check current interval")
            if "phase" in spec:
                if not isfinite(row["center_rad"]) or not 0 <= row["radius_rad"] <= pi:
                    raise ValueError("check phase arc")
            else:
                if row["disks"].keys() != spec["references"].keys():
                    raise ValueError("supply one disk per coherent channel")
                for disk in row["disks"].values():
                    film_instrument._array(disk["center_sqrt_W"], (2,))
                    if not 0 <= disk["radius_sqrt_W"] < np.inf:
                        raise ValueError("invalid complex radius")
    reports = {}
    pool = []
    for key, scenario in scenarios.items():
        thermal, readings = {}, {}
        report = dict(thermal=thermal, predictions=readings)
        reports[key] = report
        for role, rows in split.items():
            checks = {}
            for name, row in rows.items():
                prediction = _predict(row["setup"], scenario, thermal, readings, setups, models, exposures)
                checks[name] = _compare(prediction, row, sigma_margin)
            report[role] = checks
            if role == "hot":
                if "outside" in checks.values():
                    report["calibration"] = "excluded"
                    break
                report["calibration"] = "retained" if set(checks.values()) == {"inside"} else "possible"
                pool.append(report)

    def all_inside(role):
        return all(set(r[role].values()) == {"inside"} for r in pool)

    status = ("inconsistent" if not pool else
              "validation_failed" if any("outside" in r["blind"].values() for r in pool) else
              "unresolved" if not any(r["calibration"] == "retained" for r in pool) else
              "unvalidated" if not all_inside("blind") else
              "pass" if all_inside("system") else
              "fail" if all("outside" in r["system"].values() for r in pool) else "unresolved")
    return dict(status=status, reports=reports, scenarios=scenarios, observations=observations,
                requirements=requirements, setups=setups, sigma_margin=sigma_margin,
                calibration_source={r: model["source"] for r, model in models.items()})


def example():
    """Two synthetic illuminated regions, one hot witness and a separate part."""
    model = ff.example()["models"]["T"]

    def exposure(thickness):
        layer = dict(thickness_nm=thickness, group="batch", n_u=[2., .1], n_v=2., n_z=2.,
                     dn_per_K=.003, dk_per_K=[.001, 0., 0.], expansion_per_K=.0001)
        def patch(amplitude):
            state = dict(wavelength_nm=600, angle_deg=0,
                         incident=[[amplitude, 0], [0, 0], [0, 0], [0, 0]])
            return dict(area_m2=1e-9, states=[state])
        return dict(layers=[layer], patches=dict(left=patch(.04), right=patch(.02)),
                    conduction=dict(conductivity_W_mK=[2], cooling_W_m2K=[0, 2e4]),
                    lateral_W_mK=[200], edges=[["left", "right", 3e-5, 3e-5]],
                    reference_K=300, valid_K=[290, 370], tolerance_K=1e-8, max_steps=24)

    def scenario(scale, shift, gain, bias):
        return dict(process=dict(batch=dict(scale=scale)), bath_shift_K=shift,
                    drifts=dict(T=dict(gain=gain, offset_A=0., bias_rad=bias)))

    setups = {e: dict(exposure=e, receiver="T", footprint=["left", "right"],
                      phase=dict(patch="left", state=0, component="s",
                                 reference_rad=0., floor_W=1e-10)) for e in ("coupon", "part")}
    rows = [dict(id=e, source="synthetic illustration", kind="synthetic", split=role,
                 setup=e, interval_A=[.002, .003], center_rad=1.6, radius_rad=.5)
            for e, role in (("coupon", "hot"), ("part", "blind"))]
    return dict(models=dict(T=model), scenarios=dict(base=scenario(1., 0., 1., 0.),
                warm=scenario(1.04, 5., 1.02, .7)), setups=setups, observations=rows,
                exposures=dict(coupon=exposure(75), part=exposure(90)), sigma_margin=2.,
                requirements=dict(signal=dict(setup="part", interval_A=[.002, .0029],
                                              center_rad=1.9, radius_rad=.2)))


def _affine(center, axes, values):
    """Apply shared latent coordinates to explicitly named scenario leaves."""
    from copy import deepcopy
    result = deepcopy(center)
    if not axes or len(axes) != len(values):
        raise ValueError("supply one coordinate per drift axis")
    for terms, x in zip(axes.values(), values):
        if not terms or not -1 <= x <= 1:
            raise ValueError("use nonempty axes with coordinates in [-1,1]")
        seen = set()
        for term in terms:
            *path, change = term
            if (tuple(path) in seen or not isfinite(change) or
                    not (path == ["bath_shift_K"] or
                         len(path) == 3 and path[0] in ("process", "drifts", "references", "timing"))):
                raise ValueError("use distinct scenario paths with finite slopes")
            seen.add(tuple(path))
            obj = result
            for name in path[:-1]:
                obj = obj[name]
            obj[path[-1]] += change*float(x)
    return result


def _span(axes, *path):
    return sum(abs(term[-1]) for terms in axes.values() for term in terms
               if list(term[:-1]) == list(path))


def fit(*, scenarios, drift_axes, starts, max_nfev, observations, requirements, **kwargs):
    """Bounded local fits on hot records only, with a frozen blind evaluation."""
    from scipy.optimize import least_squares

    if (len(scenarios) != 1 or not starts or type(max_nfev) is not int or max_nfev < 1
            or not requirements):
        raise ValueError("need one center, named starts, evaluation limit and requirements")
    center, = scenarios.values()
    for r, d in center["drifts"].items():
        if d["gain"] <= _span(drift_axes, "drifts", r, "gain"):
            raise ValueError("gain must stay positive over the whole drift domain")
    for group, params in center["process"].items():
        if params.get("scale", 1.) <= _span(drift_axes, "process", group, "scale"):
            raise ValueError("scale must stay positive over the whole drift domain")
    observations = list(observations)
    hot = [row for row in observations if row["split"] == "hot"]
    if not hot:
        raise ValueError("need hot observations")
    for row in hot:
        a, b = row["interval_A"]
        if not b > a or not row.get("disks") or any(d["radius_sqrt_W"] <= 0 for d in row["disks"].values()):
            raise ValueError("fit needs positive current widths and complex radii")
        if "references" not in kwargs["setups"][row["setup"]]:
            raise ValueError("fit needs coherent reference setups")
    # Never solve blind specimens or score the system while fitting.
    def residual(x):
        case = _affine(center, drift_axes, x)
        thermal, readings = {}, {}
        errors = []
        for row in hot:
            pred = _predict(row["setup"], case, thermal, readings, kwargs["setups"],
                            kwargs["models"], kwargs["exposures"])
            if pred["status"] != "covered":
                raise ValueError("hot fit left the thermal or receiver domain")
            a, b = row["interval_A"]
            errors.append((2*pred["current_A"]-a-b)/(b-a))
            for k, disk in row["disks"].items():
                delta = complex(*pred["complex_sqrt_W"][k])-complex(*disk["center_sqrt_W"])
                errors.extend([delta.real/disk["radius_sqrt_W"], delta.imag/disk["radius_sqrt_W"]])
        return errors

    local = {}
    trials = {}
    for name, start in starts.items():
        if start.keys() != drift_axes.keys():
            raise ValueError("each starting point must name every drift axis")
        sol = least_squares(residual, [start[key] for key in drift_axes],
                            bounds=(-1., 1.), max_nfev=max_nfev)
        trials[name] = _affine(center, drift_axes, sol.x)
        local[name] = dict(coordinates=dict(zip(drift_axes, sol.x.tolist())),
                           cost=float(sol.cost), reason=sol.message, evaluations=sol.nfev,
                           terminated=bool(sol.success), singular_values=np.linalg.svd(
                               sol.jac, compute_uv=False).tolist())
    result = screen(scenarios=trials, observations=observations,
                    requirements=requirements, **kwargs)
    return dict(result, fits=local, center=center, drift_axes=drift_axes,
                point_status=result["status"], status="local_candidates")


def design(*, seed, thermal, assignments, study):
    """Build air-port phase recipes, then apply paired process and hot screens."""
    from . import film_seed

    if (seed["stack"] != dict(incident_n=1., substrate_n=1.) or seed["scenarios"]
            or set(assignments) != set(study["exposures"])):
        raise ValueError("use air ports, one recipe per exposure and process in study only")
    cold = film_seed.solve(**seed)
    inputs = {row["id"]: row["stack"]["layers"]
              for row in cold["design"]["input"]["candidates"]}
    exposures = {}
    violations = []
    for name, recipe in assignments.items():
        spec = study["exposures"][name]
        if "layers" in spec:
            raise ValueError("layers come from the design")
        layers = []
        for i, layer in enumerate(inputs[recipe]):
            attrs = thermal[layer["material_id"]]
            if set(attrs)-{"group", "dn_per_K", "dk_per_K", "expansion_per_K", "slices"}:
                raise ValueError("thermal data must preserve the nominal design")
            n = layer["n"]
            d = layer["thickness_nm"]
            layers.append(dict(attrs, n_u=n, n_v=n, n_z=n, thickness_nm=d))
            low, high = layer["bounds_nm"]
            for key, scenario in study["scenarios"].items():
                scale = scenario["process"][attrs["group"]].get("scale", 1.)
                span = _span(study.get("drift_axes", {}), "process", attrs["group"], "scale")
                for extreme in sorted({scale-span, scale+span}):
                    if not low <= d*extreme <= high:
                        violations.append(dict(exposure=name, layer=i, scenario=key, thickness_nm=d*extreme))
        exposures[name] = dict(spec, layers=layers)
    feasible = set(assignments.values()) <= set(cold["design"]["result"]["feasible"])
    operation = fit if "drift_axes" in study else screen
    report = operation(**dict(study, exposures=exposures))
    status = ("outside_process" if violations else "cold_failed" if not feasible else report["status"])
    return dict(status=status, cold=cold, assignments=assignments, violations=violations,
                exposures=exposures, hot=report)


def design_example():
    """Quarter-wave witness and 1.2-quarter product on the same deposition line."""
    study = example()
    for e in study["exposures"].values():
        del e["layers"]
    sample = dict(wavelength_nm=600, angle_deg=0, polarization="s", weight=1)
    seed = dict(source="synthetic", stack=dict(incident_n=1, substrate_n=1),
                materials=dict(H=dict(n=[2, .1], bounds_nm=[70, 95])),
                scenarios=[], tick_nm=1,
                recipes=[dict(id=name, wavelength_nm=600, angle_deg=0, quarters=[["H", q]])
                         for name, q in (("Q", 1.), ("Q12", 1.2))],
                targets=[dict(id="signal", quantity="T", direction="max", limit=.5,
                              reduction="worst", weight=1, samples=[sample])])
    attrs = dict(group="batch", dn_per_K=.003, dk_per_K=.001, expansion_per_K=.0001)
    return dict(seed=seed, thermal=dict(H=attrs), assignments=dict(coupon="Q", part="Q12"),
                study=study)


def transient_example():
    """Pulsed witness and part with two quadratures per analyzer."""
    job = design_example()
    study = job["study"]
    del study["scenarios"]["warm"]
    study.update(drift_axes=dict(run=[["process", "batch", "scale", .03],
                                      ["bath_shift_K", 2.], ["drifts", "T", "gain", .02]],
                                 clock=[["drifts", "T", "bias_rad", .2],
                                        ["drifts", "T", "offset_A", 1e-5]]),
                 starts=dict(nominal=dict(run=0., clock=0.)), max_nfev=15)
    for exp in study["exposures"].values():
        exp["transient"] = dict(capacity_J_m3K=[2e6], frames=[
            dict(step_s=3e-6, steps=2, power_scale=dict(left=1., right=1.)),
            dict(step_s=2e-6, steps=1, power_scale=dict(left=.1, right=0.))])
        exp["patches"]["left"]["states"][0]["incident"][1] = [0, .01]
    for spec in study["setups"].values():
        del spec["phase"]
        spec.update(step=1, references=dict(
            linear=dict(patch="left", state=0, jones=[[1., 0], [0, 0]]),
            elliptic=dict(patch="left", state=0, jones=[[.6, 0], [0, .8]])))
    # Synthetic injected run=.4, clock=-.35. Save rounded observations
    # explicitly so a later solver change cannot regenerate its own targets.
    data = {"coupon": (.00234882676558, [.00218852836, .02971696421], [.00175082269, .02377357136]),
            "part": (.00240204238025, [-.00596047999, .02954056953], [-.00476838399, .02363245563])}
    for row in study["observations"] + list(study["requirements"].values()):
        del row["center_rad"], row["radius_rad"]
        current, linear, elliptic = data[row["setup"]]
        if "id" in row:
            row.update(interval_A=[current-2e-5, current+2e-5])
        else:
            linear, elliptic = [-.006, .03], [-.005, .024]
        row.update(disks={k: dict(center_sqrt_W=z, radius_sqrt_W=.0001 if "id" in row else .001)
                          for k, z in (("linear", linear), ("elliptic", elliptic))})
    return job


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--solve", action="store_true", help="single thermal exposure")
    group.add_argument("--design", action="store_true", help="synthesize and screen phase recipes")
    group.add_argument("--transient", action="store_true", help="design and fit a pulsed study")
    args = parser.parse_args()
    if args.example:
        job = transient_example() if args.transient else design_example() if args.design else example()
        if args.solve:
            job = dict(job["exposures"]["part"], process=job["scenarios"]["base"]["process"])
    else:
        operation = design if args.design or args.transient else solve if args.solve else screen
        job = operation(**json.load(sys.stdin))
    print(json.dumps(job, allow_nan=False))
