"""Positive periodic weight for uniform thermal contraction and posterior error."""
from .guided_phase_trap import _audit, _candidate, _response, _setup, _variation, _drive
from .guided_depth_trap import _source
from .guided_thermal_trap import _surface
from .film_loads import _vector


def _majorant(data, source, weight, phases, *, decay=0.):
    """Continuous response to the weighted source, maximized over depth."""
    drive = _drive(data["incident_W"], data["peak_W"], weight)
    return _profile_bound(data, drive[:, None]*source, phases, decay=decay)


def _profile_bound(data, watts, phases, *, magnitude=False, decay=0.):
    import numpy as np
    coeff, error = _response(data["thermal"], watts, data["frequency_Hz"], decay=decay)
    samples = np.fft.irfft(coeff, n=phases, axis=0, norm="forward")
    edge = (abs(samples) if magnitude else samples)+_variation(coeff, phases)
    return (np.maximum(edge[:, 1:], edge[:, :-1])+error).max(axis=1), coeff[:, 0]


def weighted_trap(*, iterations, cells, phases, order, samples, phase_residual=False,
                  drive_errors_W=None, align_peak=False, interpolate=False, moment=False, **data):
    """Check a depth box after weighting time by iterated front responses."""
    import numpy as np
    if type(moment) is not bool or (moment and (not interpolate or (drive_errors_W is not None and not align_peak))):
        raise ValueError("depth moment requires interpolation, with peak alignment for uncertain drives")
    if type(interpolate) is not bool or (interpolate and not phase_residual):
        raise ValueError("interpolation requires phase_residual")
    if type(align_peak) is not bool or (align_peak and drive_errors_W is None):
        raise ValueError("align_peak requires drive errors")
    if type(phase_residual) is not bool:
        raise ValueError("phase_residual must be boolean")
    if (type(iterations) is not int or iterations < 0 or type(phases) is not int
            or (not phase_residual and phases <= 2*(iterations+1))):
        raise ValueError("need nonnegative weight iterations and enough phases")
    power_error = 0.
    aligned = None
    if drive_errors_W is not None:
        if not phase_residual or not _vector(drive_errors_W, 3) or min(drive_errors_W) < 0:
            raise ValueError("need phase_residual and nonnegative mean, cosine, sine errors in watts")
        a, b, c = drive_errors_W
        if align_peak:
            # hypot(A+b,c) - A dominates the lower amplitude excursion.
            x = data["peak_W"]+b
            amplitude = b+c*(c/(np.hypot(x, c)+x)) if c else b
            aligned = (a, float(amplitude))
            power_error = sum(aligned)
        else:
            power_error = a+float(np.hypot(b, c))
    box = _setup(data, cells, phases, order, samples, power_error)
    if "image" not in box:
        return dict(status=box["status"], stage="depth", depth=box, power_error_W=power_error)
    low, high = box["low_K"], box["high_K"]
    _, upper, derivative, *extra_terms = _source(data["pump"], low, high, second=interpolate)
    trial = None
    if phase_residual:
        trial = _trial(data, order, samples, cells, low, high, derivative, phases, aligned, *extra_terms, moment=moment)
        if power_error and not align_peak:
            # A constant forcing bounds the extra absorption due to the
            # drive difference at the same projected trial temperature.
            extra = _surface(data["thermal"], power_error*upper, 0.)[0]
            bound, coeff = trial[1]
            bound += extra
            coeff[0] += extra
        if power_error:
            data = dict(data, incident_W=data["incident_W"]+power_error)
        front = trial[1][1]
        weight = _forced_weight(data, derivative, order, iterations, front)
        if not weight[0].real > 0:
            return dict(status="unresolved_weight")
        weight = weight/weight[0].real
    else:
        weight = _front_weight(data, derivative, iterations, phases)
    checked = _check(data, box, derivative, weight, cells, phases, order, samples, trial)
    if drive_errors_W is not None:
        checked["power_error_W"] = power_error
        if align_peak:
            checked["phase_aligned"] = True
            checked["amplitude_error_W"] = aligned[1]
    return checked


def _forced_weight(data, derivative, order, iterations, front):
    import numpy as np
    drive, _ = _response(data["thermal"], np.tile(derivative, (order+1, 1)), data["frequency_Hz"])
    weight = np.pad(front, (0, order-1))
    for _ in range(iterations):
        # Only propose a weight here. The check retains the extra harmonic.
        forcing = _drive(data["incident_W"], data["peak_W"], weight)
        weight = drive[:, 0]*forcing[:-1]
        weight[:2] += front
    return weight


def _front_weight(data, derivative, iterations, phases):
    import numpy as np
    weight = np.array([1.+0j])
    for _ in range(iterations):
        _, front = _majorant(data, derivative, weight, phases)
        if not front[0].real > 0:
            break
        weight = front/front[0].real
    return weight


def _moment_limit(thermal, watts, frequency):
    """Temperature due to n*watts[j,k]*(x-mid_k) within each fractional-depth cell."""
    import numpy as np
    film, area = thermal["cap"], thermal["area_m2"]
    rf = film["thickness_m"]/(area*film["conductivity_W_mK"])
    rs = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    rc = film["contact_m2K_W"]/area
    memory = film["thickness_m"]*area*film["capacity_J_m3K"]*(rf/2+rs+rc)
    # The steady flux vanishes on every cell boundary and the steady
    # response vanishes in the support. Bound the harmonic correction
    # by the response to its absolute film storage rate.
    static = rf*abs(watts).sum(axis=1)/(12*watts.shape[1]**2)
    omega = 2*np.pi*frequency*np.arange(len(watts))
    return static[0]+2*np.sum(static[1:]*(1+omega[1:]*memory))


def _trial(data, order, samples, cells, low, high, derivative, phases, aligned=None, curvature=None,
           *, moment=False):
    import numpy as np
    proposed = _candidate(data, order, samples, cells, low, high, moment=moment)
    q, slope = proposed if moment else (proposed, None)
    row, err, temps, slack = _audit(data, q, low, high, derivative, phases,
                                    details=True, curvature=curvature, slope=slope)
    drive = data if aligned is None else dict(data, incident_W=data["incident_W"]+sum(aligned))
    bound, front = _majorant(drive, err, np.array([1.+0j]), phases)
    if moment:
        watts = _drive(data["incident_W"], data["peak_W"], slope)
        allowance = _moment_limit(data["thermal"], watts, data["frequency_Hz"])
        if aligned:
            # The actual moment source uses the perturbed drive. Apply
            # the same absolute harmonic limit to both extra terms.
            mean, amplitude = aligned
            if mean:
                allowance += mean*_moment_limit(data["thermal"], slope, data["frequency_Hz"])
            if amplitude:
                wave = _drive(0., 1., slope)
                allowance += amplitude*_moment_limit(data["thermal"], wave, data["frequency_Hz"])
        bound += allowance
        front[0] += allowance
    if aligned:
        # P' f - P q = P' (f-q) + (P'-P) q. Propagate the second term
        # with its signs before taking absolute values for each coefficient.
        mean, amplitude = aligned
        if mean:
            dc, _ = _profile_bound(data, q, phases, magnitude=True)
            bound += mean*dc
            front[0] += mean*max(dc)
        if amplitude:
            cosine = _drive(0., 1., q)
            ac, _ = _profile_bound(data, cosine, phases, magnitude=True)
            bound += amplitude*ac
            front[0] += amplitude*max(ac)
    return row, (bound, front), (temps, slack)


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
