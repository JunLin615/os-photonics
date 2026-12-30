"""Arbitrary bounded optical power errors around a verified thermal orbit."""
from .film_loads import _finite
from .guided_phase_weight import _majorant, _forced_weight
from .guided_phase_trap import _variation
from .guided_recovery import _validate, _rates, _prepare, _unavailable, _memory
from .guided_thermal_trap import _surface


def _forcing(thermal, absorption):
    """DC temperature and maximum initial heating rate per watt."""
    film = thermal["cap"]
    capacity = thermal["area_m2"]*film["thickness_m"]*film["capacity_J_m3K"]
    dc = _surface(thermal, absorption, 0.)[0]
    return dc, float(max(absorption)*len(absorption)/capacity)


def _rolling(dc, speed, memory, duration, window):
    """Group enough recent sliding windows to sum a geometric history bound."""
    import math
    if duration == 0.:
        return 0.
    count = 2*memory/window
    if not math.isfinite(count):
        return dc
    batches = max(1, math.ceil(count))
    contraction = memory/(batches*window)
    return min(dc, batches*duration*speed/(1-contraction))


def disturbance(*, initial_K, rates_per_s, errors, cells, phases, order, samples, iterations,
                weight_steps, paired=False, **data):
    """Bound temperature for each power error, then decay if the error stops.

    errors is a list of [absolute power limit in W, total duration in s].
    Append a sliding window in seconds for a per-window duration limit.
    Use None for unrestricted duration. The drive remains nonnegative.
    """
    import numpy as np
    _validate(initial_K, rates_per_s)
    if type(paired) is not bool:
        raise ValueError("paired must be boolean")
    if not isinstance(errors, (tuple, list)) or not errors:
        raise ValueError("need at least one error case")
    for pair in errors:
        if not isinstance(pair, (tuple, list)) or len(pair) not in (2, 3):
            raise ValueError("need [power error, total duration]")
        power, duration = pair[:2]
        if (not _finite(power) or not 0 <= power <= data["incident_W"]-data["peak_W"]
                or (duration is not None and (not _finite(duration) or duration < 0))):
            raise ValueError("check duration and nonnegative perturbed drive")
        if len(pair) == 3 and (not _finite(pair[2]) or pair[2] <= 0 or duration is None or duration > pair[2]):
            raise ValueError("need a positive window at least as long as the on-time")
    orbit, state = _prepare(data, cells, phases, order, samples, iterations, weight_steps, None)
    if state is None:
        return _unavailable(orbit)
    _, weight, bottom, top, derivative, absorption = state
    if paired:
        proposal = _forced_weight(data, derivative, order, iterations, np.array([1.+0j, 0j]))
        width = _variation(proposal, phases)
        center = np.fft.irfft(proposal, n=phases, norm="forward")
        lower, upper = center-width, center+width
        if not np.min(lower) > 0 or not np.isfinite(upper).all():
            return dict(status="unresolved_weight", orbit=orbit, checks=[])
    else:
        proposal, lower, upper = weight, bottom, top
    response, _ = _majorant(data, derivative, proposal, phases)
    ratio = float(np.max(response/lower))
    if not 0 <= ratio < 1.:
        return dict(status="unresolved_contraction", orbit=orbit, checks=[])
    dc, speed = _forcing(data["thermal"], absorption)
    available = orbit["inner_margin_K"]-data["guard_K"]
    checks = []
    gap = min(lower-response) if paired else min(lower)*(1-ratio)
    for pair in errors:
        power, duration = pair[:2]
        if len(pair) == 3:
            forcing = power*_rolling(dc, speed, _memory(data["thermal"]), duration, pair[2])
            timing = dict(on_s=duration, window_s=pair[2])
        else:
            forcing = power*(dc if duration is None else min(dc, duration*speed))
            timing = dict(total_s=duration)
        bound = float((initial_K+forcing)*max(upper)/gap)
        if not np.isfinite(bound):
            return dict(status="unresolved_numerical", orbit=orbit, checks=checks)
        safe = bound < available
        rates = []
        if safe:
            # The input bound already proves non-exit for all time.
            shifted = _rates(data, weight, bottom, top, derivative, orbit, bound, rates_per_s)
            if shifted["status"] != "computed":
                return dict(status=shifted["status"], orbit=orbit, checks=checks)
            for row in shifted["checks"]:
                if "film_envelope_K" in row:
                    row = dict(row, status="decay_after_stop")
                rates.append(row)
        checks.append(dict(error_W=power, **timing, forcing_K=forcing,
                           status="in_box" if safe else "unresolved_margin",
                           conditional_bound_K=bound, after_stop=rates))
    return dict(status="computed", orbit=orbit, checks=checks, available_K=available,
                ratio=ratio, steady_K_W=dc, rate_K_s_W=speed)
