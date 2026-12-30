"""Continuous free perturbation bound for a verified periodic thermal response."""
from .film_loads import _finite
from .guided_phase_trap import phase_trap


def _memory(thermal):
    """Maximum DC rise due to heating each material by one kelvin per second."""
    cap, area = thermal["cap"], thermal["area_m2"]
    film = cap["thickness_m"]*area*cap["capacity_J_m3K"]
    base = thermal["height_m"]*area*thermal["capacity_J_m3K"]
    rf = cap["thickness_m"]/(area*cap["conductivity_W_mK"])
    rs = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    rc = cap["contact_m2K_W"]/area
    return film*(rf/2+rc+rs)+base*rs/2


def recovery(*, initial_K, rates_per_s, **data):
    """Sufficient exponential envelope about a drive-periodic solution.

    Initial error is a uniform bound on both film and support, at any
    starting phase. The bath and optical drive are unchanged.
    """
    import math
    _validate(initial_K, rates_per_s)
    orbit = phase_trap(**data)
    if orbit["status"] != "unique_in_box":
        return dict(status="unavailable", orbit=orbit, checks=[])
    available = orbit["inner_margin_K"]-orbit["radius_K"]-data["guard_K"]
    memory = _memory(data["thermal"])
    checks = []
    for rate in rates_per_s:
        ratio = orbit["ratio"]+rate*memory
        status = "unresolved_rate"
        bound = None
        if ratio < 1.:
            bound = initial_K/(1-ratio)
            status = "decay" if bound < available else "unresolved_margin"
        if not math.isfinite(ratio) or (bound is not None and not math.isfinite(bound)):
            return dict(status="unresolved_numerical", orbit=orbit, checks=checks)
        checks.append(dict(rate_per_s=rate, shifted_ratio=ratio, envelope_K=bound, status=status))
    return dict(status="computed", orbit=orbit, checks=checks, available_K=available, memory_s=memory)


def _validate(initial_K, rates_per_s):
    if (not _finite(initial_K) or initial_K < 0 or not isinstance(rates_per_s, (tuple, list))
            or not rates_per_s or not all(_finite(r) and r > 0 for r in rates_per_s)):
        raise ValueError("provide a nonnegative perturbation and positive decay rates")


def weighted_recovery(*, initial_K, rates_per_s, cells, phases, order, samples, iterations,
                      weight_steps, drive_errors_W=None, **data):
    """Free recovery with a shifted heat response, for each allowed fixed drive."""
    _validate(initial_K, rates_per_s)
    orbit, state = _prepare(data, cells, phases, order, samples, iterations, weight_steps, drive_errors_W)
    if state is None:
        return _unavailable(orbit)
    upper, weight, bottom, top, derivative, _ = state
    return _rates(upper, weight, bottom, top, derivative, orbit, initial_K, rates_per_s)


def _unavailable(orbit):
    status = "unresolved_weight" if orbit["status"] == "unique_in_box" else "unavailable"
    return dict(status=status, orbit=orbit, checks=[])


def _prepare(data, cells, phases, order, samples, iterations, weight_steps, drive_errors_W):
    import numpy as np
    from .guided_phase_trap import _setup, _variation
    from .guided_depth_trap import _source
    from .guided_phase_weight import weighted_trap, _front_weight

    if (type(weight_steps) is not int or weight_steps < 0 or type(phases) is not int
            or phases <= 2*(weight_steps+1)):
        raise ValueError("need nonnegative weight steps and resolved phase harmonics")
    orbit = weighted_trap(**data, cells=cells, phases=phases, order=order, samples=samples,
                          iterations=iterations, phase_residual=True, interpolate=True, moment=True,
                          drive_errors_W=drive_errors_W, align_peak=drive_errors_W is not None)
    if orbit["status"] != "unique_in_box":
        return orbit, None
    error = orbit.get("power_error_W", 0.)
    box = _setup(data, cells, phases, order, samples, error)
    _, absorption, derivative = _source(data["pump"], box["low_K"], box["high_K"])
    upper = dict(data, incident_W=data["incident_W"]+error)
    weight = _front_weight(upper, derivative, weight_steps, phases)
    values = np.fft.irfft(weight, n=phases, norm="forward")
    width = _variation(weight, phases)
    bottom, top = values-width, values+width
    if not min(bottom) > 0. or not np.isfinite(top).all():
        return orbit, None
    return orbit, (upper, weight, bottom, top, derivative, absorption)


def _rates(data, weight, bottom, top, derivative, orbit, initial_K, rates_per_s):
    import numpy as np
    from .guided_phase_weight import _majorant

    memory = _memory(data["thermal"])
    available = orbit["inner_margin_K"]-data["guard_K"]
    checks = []
    for rate in rates_per_s:
        margin = 1-rate*memory
        if not margin > 0:
            checks.append(dict(rate_per_s=rate, status="unresolved_memory"))
            continue
        response, _ = _majorant(data, derivative, weight, len(bottom), decay=rate)
        ratio = float(np.max(response/bottom))
        if not np.isfinite(ratio) or ratio < 0.:
            return dict(status="unresolved_numerical", orbit=orbit, checks=checks)
        if ratio >= 1:
            checks.append(dict(rate_per_s=rate, status="unresolved_rate", shifted_ratio=ratio))
            continue
        film = float(initial_K*max(top)/(min(bottom)*margin*(1-ratio)))
        support = film/margin
        if not np.isfinite(support):
            return dict(status="unresolved_numerical", orbit=orbit, checks=checks)
        checks.append(dict(rate_per_s=rate, status="decay" if film < available else "unresolved_margin",
                           shifted_ratio=ratio, film_envelope_K=film, support_envelope_K=support))
    # One independent non-exit proof makes every finite-horizon estimate
    # valid globally for this same drive, orbit and initial class.
    independent = [c["rate_per_s"] for c in checks if c["status"] == "decay"]
    joint = [c["rate_per_s"] for c in checks if "film_envelope_K" in c] if independent else []
    return dict(status="computed", orbit=orbit, checks=checks, available_K=available, memory_s=memory,
                independent_rates_per_s=independent, joint_rates_per_s=joint,
                weight_bounds=[float(min(bottom)), float(max(top))])
