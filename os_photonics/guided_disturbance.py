"""Arbitrary bounded optical power errors around a verified thermal orbit."""
from .film_loads import _finite
from .guided_phase_weight import _majorant
from .guided_recovery import _validate, _rates, _prepare, _unavailable
from .guided_thermal_trap import _surface


def _forcing(thermal, absorption):
    """DC temperature and maximum initial heating rate per watt."""
    film = thermal["cap"]
    capacity = thermal["area_m2"]*film["thickness_m"]*film["capacity_J_m3K"]
    dc = _surface(thermal, absorption, 0.)[0]
    return dc, float(max(absorption)*len(absorption)/capacity)


def disturbance(*, initial_K, rates_per_s, errors, cells, phases, order, samples, iterations,
                weight_steps, **data):
    """Bound temperature for each power error, then decay if the error stops.

    errors is a list of [absolute power limit in W, total duration in s].
    Use None for unrestricted duration. The drive remains nonnegative.
    """
    import numpy as np
    _validate(initial_K, rates_per_s)
    if not isinstance(errors, (tuple, list)) or not errors:
        raise ValueError("need at least one error case")
    for pair in errors:
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError("need [power error, total duration]")
        power, duration = pair
        if (not _finite(power) or not 0 <= power <= data["incident_W"]-data["peak_W"]
                or (duration is not None and (not _finite(duration) or duration < 0))):
            raise ValueError("check duration and nonnegative perturbed drive")
    orbit, state = _prepare(data, cells, phases, order, samples, iterations, weight_steps, None)
    if state is None:
        return _unavailable(orbit)
    _, weight, bottom, top, derivative, absorption = state
    response, _ = _majorant(data, derivative, weight, phases)
    ratio = float(np.max(response/bottom))
    if not 0 <= ratio < 1.:
        return dict(status="unresolved_contraction", orbit=orbit, checks=[])
    dc, speed = _forcing(data["thermal"], absorption)
    available = orbit["inner_margin_K"]-data["guard_K"]
    checks = []
    for power, duration in errors:
        forcing = power*(dc if duration is None else min(dc, duration*speed))
        bound = float((initial_K+forcing)*max(top)/(min(bottom)*(1-ratio)))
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
        checks.append(dict(error_W=power, total_s=duration, forcing_K=forcing,
                           status="in_box" if safe else "unresolved_margin",
                           conditional_bound_K=bound, after_stop=rates))
    return dict(status="computed", orbit=orbit, checks=checks, available_K=available,
                ratio=ratio, steady_K_W=dc, rate_K_s_W=speed)
