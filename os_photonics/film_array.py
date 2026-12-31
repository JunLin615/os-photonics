"""Laterally coupled coating patches and discrete hot-state transfer tests."""
import argparse
import json
import sys
from math import isfinite, pi, remainder

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import film_feedback as ff
from . import film_instrument, film_tensor


def _network(cells, parts, patches, conduction, lateral_W_mK, edges):
    """Condense the through-plane Green blocks with a lateral graph Laplacian."""
    n = len(parts)
    k = film_instrument._array(lateral_W_mK, (cells[-1][0]+1,))
    if np.any(k < 0):
        raise ValueError("expected nonnegative in-plane conductivities")
    sheet = np.array([k[i]*part["thickness_nm"]*1e-9
                      for (i, j), part in zip(cells, parts)])
    blocks, fractions = [], []
    starts = {}
    for name, patch in patches.items():
        if not name.strip() or set(patch) != {"area_m2", "states"}:
            raise ValueError("supply a named area and states per patch")
        starts[name] = len(blocks)*n
        response = ff._response(cells, parts, area_m2=patch["area_m2"], **conduction)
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
        conductance.extend(sheet*(width_m/distance_m))
    size = n*len(blocks)
    m = len(pairs)
    incidence = sparse.csr_matrix((np.tile([1., -1.], m), np.asarray(pairs, int).ravel(),
                                   np.arange(0, 2*m+1, 2)), shape=(m, size))
    g = np.asarray(conductance)
    laplacian = incidence.T @ incidence.multiply(g[:, None])
    resistance = sparse.block_diag(blocks, format="csr")
    # q = absorbed - L @ rise. Each axial block sees this net source.
    system = sparse.eye(size) + resistance @ laplacian
    factor = splu(system.tocsc())

    cooling = sparse.block_diag(fractions, format="csr")

    def target(power):
        rise = factor.solve(resistance @ power.ravel())
        flow = g*(incidence @ rise)
        net = power.ravel() - incidence.T @ flow
        faces = cooling @ net
        return rise.reshape(power.shape), flow.reshape(-1, n), faces.reshape(-1, 2)

    return target


def solve(*, layers, patches, conduction, lateral_W_mK, edges, reference_K,
          valid_K, tolerance_K, max_steps, process=None, bath_shift_K=0., relaxation=1.):
    """Iterate tensor film absorption in registered patches at a shared bath."""
    low, high = valid_K
    bath = reference_K + bath_shift_K
    if (not layers or not patches or type(max_steps) is not int or max_steps < 1
            or not 0 < low <= reference_K <= high < np.inf
            or not low <= bath <= high or not 0 < tolerance_K < np.inf
            or not 0 < relaxation <= 1):
        raise ValueError("check reference, bath, domain and iteration controls")
    cells, parts = zip(*ff._segments(layers, {} if process is None else process))
    target = _network(cells, parts, patches, conduction, lateral_W_mK, edges)
    for patch in patches.values():
        for state in patch["states"]:
            if (set(state) != {"angle_deg", "wavelength_nm", "incident"}
                    or np.ndim(state["angle_deg"]) or np.ndim(state["wavelength_nm"])):
                raise ValueError("use discrete illumination states")
    t = np.full((len(patches), len(parts)), bath, float)
    residuals = []
    status = "unresolved"
    for step in range(max_steps):
        power = np.zeros_like(t)
        fields = {}
        for i, (name, patch) in enumerate(patches.items()):
            fields[name] = []
            for state in patch["states"]:
                hot = [ff._hot(part, temp-reference_K, state["wavelength_nm"])
                       for part, temp in zip(parts, t[i])]
                optical = film_tensor.solve(hot, **state)
                power[i] += optical["layer_W"]
                fields[name].append(dict(state, outgoing=optical["outgoing"],
                                         slice_W=optical["layer_W"],
                                         balance_W=optical["balance_W"]))
        rise, flow, faces = target(power)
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
                                    fields=fields[name]) for i, name in enumerate(patches)},
                edges=edges, edge_slice_W=flow.tolist(), residuals_K=residuals,
                balance_W=float(power.sum()-faces.sum()))


def _read(result, setup, model, drift):
    if result["status"] != "converged":
        return dict(status=result["status"])
    start = {"reflection": 0, "transmission": 2}[model["port"]]
    # One tagged coherent component for phase. Sum the intensity receiver's
    # full footprint incoherently, applying the dark current only once.
    rays = []
    for name in setup["footprint"]:
        for field in result["patches"][name]["fields"]:
            rays.append(dict(wavelength_nm=field["wavelength_nm"], angle_deg=field["angle_deg"],
                             sp_sqrt_W=field["outgoing"][start:start+2]))
    readout = film_instrument.read(model, rays)
    if readout["current_A"] is None:
        return readout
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
    phase = prediction["phase_rad"]
    if phase is None:
        return "unknown"
    if abs(remainder(phase-limits["center_rad"], 2*pi)) > limits["radius_rad"]:
        return "outside"
    return "inside" if a <= value-pad and value+pad <= b else "overlap"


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
        footprint, phase = s["footprint"], s["phase"]
        if (s["receiver"] not in models or len(set(footprint)) != len(footprint)
                or not set(footprint) <= patches.keys() or phase["patch"] not in footprint
                or phase["component"] not in ("s", "p") or type(phase["state"]) is not int
                or not 0 <= phase["state"] < len(patches[phase["patch"]]["states"])
                or not isfinite(phase["reference_rad"]) or not 0 <= phase["floor_W"] < np.inf):
            raise ValueError("register distinct patches and one coherent channel")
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
            if (row["setup"] not in setups or not -np.inf < a <= b < np.inf
                    or not isfinite(row["center_rad"]) or not 0 <= row["radius_rad"] <= pi):
                raise ValueError("check current interval and phase arc")
    reports = {}
    pool = []
    for key, scenario in scenarios.items():
        thermal, readings = {}, {}
        report = dict(thermal=thermal, predictions=readings)
        reports[key] = report
        for role, rows in split.items():
            checks = {}
            for name, row in rows.items():
                k = row["setup"]
                spec = setups[k]
                e, r = spec["exposure"], spec["receiver"]
                if e not in thermal:
                    thermal[e] = solve(**exposures[e], process=scenario["process"],
                                       bath_shift_K=scenario["bath_shift_K"])
                if k not in readings:
                    readings[k] = _read(thermal[e], spec, models[r], scenario["drifts"][r])
                checks[name] = _compare(readings[k], row, sigma_margin)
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
                if not low <= d*scale <= high:
                    violations.append(dict(exposure=name, layer=i, scenario=key, thickness_nm=d*scale))
        exposures[name] = dict(spec, layers=layers)
    feasible = set(assignments.values()) <= set(cold["design"]["result"]["feasible"])
    report = screen(**dict(study, exposures=exposures))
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--solve", action="store_true", help="single thermal exposure")
    group.add_argument("--design", action="store_true", help="synthesize and screen phase recipes")
    args = parser.parse_args()
    if args.example:
        job = design_example() if args.design else example()
        if args.solve:
            job = dict(job["exposures"]["part"], process=job["scenarios"]["base"]["process"])
    else:
        operation = design if args.design else solve if args.solve else screen
        job = operation(**json.load(sys.stdin))
    print(json.dumps(job, allow_nan=False))
