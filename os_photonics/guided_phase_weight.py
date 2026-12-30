"""Positive periodic weight for uniform thermal contraction and posterior error."""
from .guided_phase_trap import _audit, _candidate, _response, _setup, _variation
from .guided_depth_trap import _source


def _drive(mean, peak, weight):
    """Multiply a positive-frequency expansion by a nonnegative cosine drive."""
    import numpy as np
    out = np.pad(weight*mean, (0, 1))
    out[1:] += .5*peak*weight
    if len(weight) > 1:
        out[:len(weight)-1] += .5*peak*weight[1:]
        out[0] += .5*peak*weight[1].conj()
    return out


def _majorant(data, source, weight, phases):
    """Continuous response to the weighted source, maximized over depth."""
    import numpy as np
    drive = _drive(data["incident_W"], data["peak_W"], weight)
    coeff, error = _response(data["thermal"], drive[:, None]*source, data["frequency_Hz"])
    samples = np.fft.irfft(coeff, n=phases, axis=0, norm="forward")
    edge = samples+_variation(coeff, phases)
    return (np.maximum(edge[:, 1:], edge[:, :-1])+error).max(axis=1), coeff[:, 0]


def weighted_trap(*, iterations, cells, phases, order, samples, phase_residual=False, **data):
    """Check a depth box after weighting time by iterated front responses."""
    import numpy as np
    if type(phase_residual) is not bool:
        raise ValueError("phase_residual must be boolean")
    if (type(iterations) is not int or iterations < 0 or type(phases) is not int
            or (not phase_residual and phases <= 2*(iterations+1))):
        raise ValueError("need nonnegative weight iterations and enough phases")
    box = _setup(data, cells, phases, order, samples)
    if "image" not in box:
        return dict(status=box["status"], stage="depth", depth=box)
    low, high = box["low_K"], box["high_K"]
    derivative = _source(data["pump"], low, high)[2]
    trial = None
    if phase_residual:
        trial = _trial(data, order, samples, cells, low, high, derivative, phases)
        front = trial[1][1]
        drive, _ = _response(data["thermal"], np.tile(derivative, (order+1, 1)), data["frequency_Hz"])
        weight = np.pad(front, (0, order-1))
        for _ in range(iterations):
            # Only propose a weight here. The check retains the extra harmonic.
            forcing = _drive(data["incident_W"], data["peak_W"], weight)
            weight = drive[:, 0]*forcing[:-1]
            weight[:2] += front
        if not weight[0].real > 0:
            return dict(status="unresolved_weight")
        weight = weight/weight[0].real
    else:
        weight = _front_weight(data, derivative, iterations, phases)
    return _check(data, box, derivative, weight, cells, phases, order, samples, trial)


def _front_weight(data, derivative, iterations, phases):
    import numpy as np
    weight = np.array([1.+0j])
    for _ in range(iterations):
        _, front = _majorant(data, derivative, weight, phases)
        if not front[0].real > 0:
            break
        weight = front/front[0].real
    return weight


def _trial(data, order, samples, cells, low, high, derivative, phases):
    import numpy as np
    q = _candidate(data, order, samples, cells, low, high)
    row, err, temps, slack = _audit(data, q, low, high, derivative, phases, details=True)
    source = _majorant(data, err, np.array([1.+0j]), phases)
    return row, source, (temps, slack)


def _check(data, box, derivative, weight, cells, phases, order, samples, trial):
    import numpy as np
    low, high = box["low_K"], box["high_K"]
    wt = np.fft.irfft(weight, n=phases, norm="forward")
    wlo, whi = wt-_variation(weight, phases), wt+_variation(weight, phases)
    if not np.min(wlo) > 0:
        return dict(status="unresolved_weight")
    sensitivity, _ = _majorant(data, derivative, weight, phases)
    ratio = float(np.max(sensitivity/wlo))
    info = dict(ratio=ratio, weight_bounds=[float(min(wlo)), float(max(whi))])
    if not ratio < 1.:
        return dict(info, status="unresolved_contraction")
    row, (source, _), (temps, slack) = trial or _trial(
        data, order, samples, cells, low, high, derivative, phases)
    residual = float(np.max(source/wlo))
    # Enforce source + radius*sensitivity <= radius*wlo in each interval.
    radius = float(np.max(source/(wlo-sensitivity))) if trial else residual/(1-ratio)
    if not np.isfinite([*row.values(), radius]).all() or not np.isfinite(whi).all():
        return dict(status="unresolved_numerical")
    # At every sample, any one cell edge suffices for exclusion.
    # Inclusion must cover both edges, interpolation, and every phase.
    split = cells//len(low)
    limits = np.minimum(np.minimum(temps[:, :-1], temps[:, 1:])-low.repeat(split),
                        high.repeat(split)-np.maximum(temps[:, :-1], temps[:, 1:]))
    outside = float(np.min(limits.min(axis=1)+radius*wt))
    inside = float(np.min((limits-slack).min(axis=1)-radius*whi))
    status = "unresolved_overlap"
    if outside < -data["guard_K"]:
        status = "excluded"
    elif inside > data["guard_K"]:
        status = "unique_in_box"
    peak = [float(max(temps[:, 0]-radius*wt)),
            float(max(temps[:, 0]+radius*whi)+row["phase_error_K"])]
    return dict(info, status=status, weighted_residual_K=residual, weighted_radius_K=radius,
                outer_margin_K=outside, inner_margin_K=inside, front_peak_K=peak)
