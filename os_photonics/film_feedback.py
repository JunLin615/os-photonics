"""Steady local thermal response and joint screening of calibrated receivers."""
import numpy as np

from . import film_instrument, film_screen, film_tensor
from .film_accept import _index


def _segments(layers, process):
    for i, layer in enumerate(film_tensor._fabricate(layers, process)):
        count = layer.get("slices", 1)
        if type(count) is not int or count < 1 or layer.get("index_error", 0) != 0:
            raise ValueError("positive slice count and point indices required")
        for key in ("axis_deg", "tilt_deg", "roll_deg", "thickness_nm"):
            if np.ndim(layer.get(key, 0)):
                raise ValueError("use discrete process samples")
        for j in range(count):
            yield (i, j), dict(layer, thickness_nm=float(layer["thickness_nm"])/count)


def _hot(layer, delta, wave):
    updated = dict(layer)
    updated["thickness_nm"] *= 1 + layer.get("expansion_per_K", 0.)*delta
    slopes = np.broadcast_to(np.asarray(layer.get("dn_per_K", 0.), float), (3,))
    loss = np.broadcast_to(np.asarray(layer.get("dk_per_K", 0.), float), (3,))
    for name, slope, dk in zip(("n_u", "n_v", "n_z"), slopes, loss):
        n = _index(layer[name], {wave})(wave)
        updated[name] = [float(n.real+slope*delta), float(n.imag+dk*delta)]
    return updated


def _contact(coefficient, area, *, face=False):
    if coefficient is None:
        return 0.
    if face and coefficient == 0:
        return np.inf
    if not 0 < coefficient < np.inf:
        raise ValueError("use positive conductance, null for ideal contact or zero for insulated face")
    return 1./coefficient/area


def conduction(*, layers, area_m2, conductivity_W_mK, cooling_W_m2K,
               interface_W_m2K=None, process=None):
    """Cell-averaged 1D steady Green function for uniform heating in each slice."""
    if not layers:
        raise ValueError("supply layers")
    cells, parts = zip(*_segments(layers, {} if process is None else process))
    return _response(cells, parts, area_m2=area_m2, conductivity_W_mK=conductivity_W_mK,
                     cooling_W_m2K=cooling_W_m2K, interface_W_m2K=interface_W_m2K)


def _response(cells, parts, *, area_m2, conductivity_W_mK, cooling_W_m2K,
              interface_W_m2K=None):
    if not 0 < area_m2 < np.inf:
        raise ValueError("supply a finite positive patch area")
    count = cells[-1][0]+1
    k = film_instrument._array(conductivity_W_mK, (count,))
    if np.any(k <= 0):
        raise ValueError("one positive through-plane conductivity per layer")
    front, rear = [_contact(x, area_m2, face=True) for x in cooling_W_m2K]
    if front == rear == np.inf:
        raise ValueError("at least one face must conduct to the bath")
    if interface_W_m2K is None:
        interface_W_m2K = [None]*(count-1)
    if len(interface_W_m2K) != count-1:
        raise ValueError("one contact per physical layer boundary")
    contacts = [_contact(x, area_m2) for x in interface_W_m2K]
    width = np.array([layer["thickness_nm"]*1e-9/k[i]/area_m2
                      for (i, j), layer in zip(cells, parts)])
    if not np.all(np.isfinite(width) & (width > 0)):
        raise ValueError("need finite positive slice resistances")
    # Resistance coordinates measured from each bath. Attach a contact only
    # to the first slice of the next physical layer, never at numerical cuts.
    before = np.array([contacts[i-1] if i and j == 0 else 0. for i, j in cells])
    left = front + np.cumsum(before+width) - width/2
    right = rear + np.cumsum((np.r_[before[1:], 0.]+width)[::-1])[::-1] - width/2
    if front == np.inf:
        matrix = np.minimum.outer(right, right)
        fractions = np.array([np.zeros(len(cells)), np.ones(len(cells))])
    elif rear == np.inf:
        matrix = np.minimum.outer(left, left)
        fractions = np.array([np.ones(len(cells)), np.zeros(len(cells))])
    else:
        total = front + rear + sum(before) + sum(width)
        if not np.isfinite(total):
            raise ArithmeticError("unresolved thermal resistance scale")
        fractions = np.array([right/total, left/total])
        matrix = np.minimum.outer(left, left)*np.minimum.outer(fractions[0], fractions[0])
    # For a source and observation in the same cell E[min(X,Y)] is
    # the center minus one sixth of its resistance width.
    matrix[np.diag_indices(len(cells))] -= width/6
    if not np.isfinite(matrix).all():
        raise ArithmeticError("nonfinite thermal matrix")
    return dict(cells=[list(c) for c in cells], resistance_K_W=matrix.tolist(),
                face_fractions=fractions.tolist())


def solve(*, layers, states, resistance_K_W=None, conduction=None, reference_K, valid_K, tolerance_K,
          max_steps, relaxation=1., process=None):
    """Iterate local flux drops and a caller supplied static heat response."""
    low, high = valid_K
    if (not layers or not states or type(max_steps) is not int or max_steps < 1
            or not 0 < low <= reference_K <= high < np.inf
            or not 0 < tolerance_K < np.inf or not 0 < relaxation <= 1):
        raise ValueError("check thermal domain, iteration controls and illumination")
    cells, parts = zip(*_segments(layers, {} if process is None else process))
    n = len(parts)
    if (resistance_K_W is None) == (conduction is None):
        raise ValueError("choose either a prescribed matrix or stack conduction")
    extra = {}
    if conduction is not None:
        response_map = _response(cells, parts, **conduction)
        resistance_K_W = response_map["resistance_K_W"]
        extra["conduction"] = response_map
    matrix = film_instrument._array(resistance_K_W, (n, n))
    if (matrix < 0).any():
        raise ValueError("expected a nonnegative static thermal response in K/W")
    for state in states:
        if (set(state) != {"angle_deg", "incident", "wavelength_nm"}
                or np.ndim(state["angle_deg"]) or np.ndim(state["wavelength_nm"])):
            raise ValueError("specify incident pairs, a single wavelength and angle per state")

    temperature = np.full(n, reference_K, float)
    residuals = []
    for step in range(max_steps):
        heat = np.zeros(n)
        fields = []
        for state in states:
            hot = [_hot(layer, t-reference_K, state["wavelength_nm"])
                   for layer, t in zip(parts, temperature)]
            response = film_tensor.solve(hot, **state)
            heat += response["layer_W"]
            fields.append(dict(state, outgoing=response["outgoing"],
                               slice_W=response["layer_W"], balance_W=response["balance_W"]))
        target = reference_K + matrix@heat
        delta = target-temperature
        residual = float(np.max(np.abs(delta)))
        if not np.isfinite(residual):
            raise ArithmeticError("nonfinite heat response")
        residuals.append(residual)
        if np.any(target < low) or np.any(target > high):
            status = "outside_domain"
            break
        if residual <= tolerance_K:
            status = "converged"
            break
        if step+1 < max_steps:
            temperature += relaxation*delta
    else:
        status = "unresolved"
    if conduction is not None:
        extra["face_W"] = (response_map["face_fractions"] @ heat).tolist()
    return dict(status=status, cells=[list(c) for c in cells], slice_W=heat.tolist(),
                temperature_K=temperature.tolist(), target_K=target.tolist(),
                residuals_K=residuals, fields=fields, **extra)


def screen(*, models, candidates, drifts, observations, exposures, setups,
           requirements, sigma_margin=0.):
    """Apply each joint readout drift to all observations under one fabrication."""
    if not drifts or not models:
        raise ValueError("need calibrated receivers and drift scenarios")
    for drift in drifts.values():
        if set(drift) != set(models):
            raise ValueError("each drift scenario must specify every receiver")
        for values in drift.values():
            if (set(values)-{"gain", "offset_A"} or not 0 < values.get("gain", 1) < np.inf
                    or not np.isfinite(values.get("offset_A", 0))):
                raise ValueError("use a positive gain and finite electronic offset")
    for spec in setups.values():
        if (set(spec) != {"receiver", "exposure"} or spec["receiver"] not in models
                or spec["exposure"] not in exposures):
            raise ValueError("register each setup with one exposure and receiver")
    hypotheses = {str(i): dict(process=p, drift=d) for i, (p, d) in enumerate(
        (p, d) for p in candidates for d in drifts)}
    thermal = {}

    def predict(pair, setup):
        spec = setups[setup]
        p, d = pair["process"], pair["drift"]
        e, r = spec["exposure"], spec["receiver"]
        cache = thermal.setdefault(p, {})
        if e not in cache:
            cache[e] = solve(process=candidates[p], **exposures[e])
        result = cache[e]
        if result["status"] != "converged":
            return dict(status=result["status"], current_range_A=None)
        model = models[r]
        start = {"reflection": 0, "transmission": 2}[model["port"]]
        rays = [dict(wavelength_nm=f["wavelength_nm"], angle_deg=f["angle_deg"],
                     sp_sqrt_W=f["outgoing"][start:start+2]) for f in result["fields"]]
        readout = film_instrument.read(model, rays)
        if readout["current_A"] is None:
            return dict(readout, current_range_A=None)
        drift = drifts[d][r]
        gain = drift.get("gain", 1.)
        current = gain*readout["current_A"] + drift.get("offset_A", 0.)
        return dict(status="covered", nominal_A=readout["current_A"],
                    current_range_A=[current, current],
                    calibration_sigma_upper_A=gain*readout["calibration_sigma_A"])

    sources = {k: v["source"] for k, v in models.items()}
    calibration = [o for m in models.values() for o in m["observations"]]
    report = film_screen._screen(hypotheses, observations, setups, requirements,
                                sigma_margin, calibration, sources, predict)
    return dict(report, hypotheses=hypotheses, thermal=thermal, setups=setups,
                drifts=drifts, candidates=candidates)


def example():
    """Synthetic quarter-wave witness, lossy product and two independent readouts."""
    models = {}
    for name, port, scale in (("R", "reflection", 1.), ("T", "transmission", 2.)):
        rows = []
        for i, (s, p) in enumerate([(0, 0), (1, 0), (0, 1), (1, 1), (1, 1j)]):
            ray = dict(wavelength_nm=600, angle_deg=0, sp_sqrt_W=[[s, 0], [p.real, p.imag]])
            rows.append(dict(id=name+str(i), split="fit", kind="synthetic", sigma_A=1e-6,
                             rays=[ray], current_A=scale*(abs(p)**2+s*s)))
        models[name] = film_instrument.calibrate(
            wavelengths_nm=[600], angles_deg=[0], source="synthetic "+name,
            observations=rows, port=port)
    state = dict(wavelength_nm=600, angle_deg=0, incident=[[1, 0], [0, 0], [0, 0], [0, 0]])
    coat = dict(group="run", n_u=2, n_v=2, n_z=2, thickness_nm=75)
    witness = dict(layers=[coat], states=[state], resistance_K_W=[[10]],
                   reference_K=300, valid_K=[290, 360], tolerance_K=1e-8, max_steps=20)
    part = dict(witness, layers=[dict(coat, n_u=[2, .1], dn_per_K=.003,
                                     expansion_per_K=1e-4, slices=2)],
                resistance_K_W=[[60, 20], [20, 40]])
    records = [dict(id=k, setup=k, split=split, current_A=value, tolerance_A=tol,
                    source="synthetic", kind="synthetic")
               for k, split, value, tol in [("test", "witness", .36, .001),
                                            ("check", "product", 1., .2)]]
    return dict(models=models, candidates=dict(a=dict(run={}), b=dict(run=dict(scale=2))),
                drifts=dict(nominal=dict(R={}, T={}), shifted=dict(R=dict(gain=1.1),
                                                                    T=dict(offset_A=.03))),
                exposures=dict(witness=witness, part=part), observations=records,
                setups=dict(test=dict(receiver="R", exposure="witness"),
                            check=dict(receiver="T", exposure="part"),
                            reflected=dict(receiver="R", exposure="part")),
                requirements=dict(reflected=[.25, .4], check=[.8, 1.2]), sigma_margin=2.)
