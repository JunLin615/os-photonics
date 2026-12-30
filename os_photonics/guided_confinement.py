"""Conditional time limit on confinement under a persistent sinusoidal drive."""
from math import isfinite, log
from .film_loads import _finite
from .guided_depth_trap import _source
from .guided_phase_trap import _setup
from .guided_phase_weight import _trial, _check, _forced_weight, _majorant
from .guided_recovery import _memory
from .guided_thermal_trap import _surface


def _delay(memory, radius, tail):
    # S(2*memory) has sup norm <= 1/2. No contact regularity at
    # the starting instant is needed for this comparison.
    steps = 0
    while radius > tail:
        radius *= .5
        steps += 1
    return 2*steps*memory


def confinement(*, cells, phases, order, samples, iterations, rates_per_s, tail_K, **data):
    """Exclude staying in range for a finite time. Initial film and support
    temperatures must lie within pump.valid_K. Drive phase is arbitrary.
    """
    import numpy as np
    if (not _finite(tail_K) or tail_K <= 0 or type(iterations) is not int or iterations < 0
            or not isinstance(rates_per_s, (list, tuple)) or not rates_per_s
            or not all(_finite(r) and r > 0 for r in rates_per_s)):
        raise ValueError("need positive tail and rates and nonnegative iterations")
    box = _setup(dict(data, history_pad_K=tail_K), cells, phases, order, samples)
    out = dict(status="unresolved", stage="depth", depth_status=box["status"],
               limit_s=None, checks=[])
    if "image" not in box and box["status"] != "excluded":
        return out
    lo, hi = data["pump"]["valid_K"]
    full = _source(data["pump"], np.full(data["segments"], lo), np.full(data["segments"], hi))
    memory = _memory(data["thermal"])
    period = 1/data["frequency_Hz"]
    # The largest DC response bounds the entire projected trajectory,
    # including the support. The same bound holds for lower comparators.
    extra = (data["incident_W"]+data["peak_W"])*_surface(data["thermal"], full[1], 0.)[0]
    initial = hi-lo+extra
    if not all(isfinite(x) and x > 0 for x in (initial, memory, period)):
        return dict(out, stage="numerical")
    entry = len(box["history"])*_delay(memory, initial, tail_K)
    out.update(entry_s=entry, memory_s=memory, initial_gap_K=initial)
    if "image" not in box:
        return dict(out, status="exit", limit_s=entry+period)
    low, high = box["low_K"], box["high_K"]
    _, _, derivative, curvature = _source(data["pump"], low, high, second=True)
    trial = _trial(data, order, samples, cells, low, high, derivative, phases,
                   curvature=curvature, moment=True)
    weight = _forced_weight(data, derivative, order, iterations, trial[1][1])
    if not weight[0].real > 0:
        return dict(out, stage="weight")
    weight /= weight[0].real
    row = _check(data, box, derivative, weight, cells, phases, order, samples, trial)
    out.update(stage="projection", projected_status=row["status"])
    if row["status"] != "excluded":
        return out
    gap = -row["outer_margin_K"]-data["guard_K"]
    out.update(stage="decay", excess_K=gap)
    from .guided_phase_trap import _variation
    lower = np.fft.irfft(weight, n=phases, norm="forward")-_variation(weight, phases)
    for rate in rates_per_s:
        check = dict(rate_per_s=rate, status="unresolved_memory")
        out["checks"].append(check)
        margin = 1-rate*memory
        if margin <= 0:
            continue
        response, _ = _majorant(data, derivative, weight, phases, decay=rate)
        ratio = float(max(response/lower))
        check.update(status="unresolved_rate")
        if not np.isfinite(response).all() or ratio < 0:
            continue
        check.update(ratio=ratio)
        if ratio >= 1:
            continue
        envelope = initial*row["weight_bounds"][1]/(min(lower)*margin*(1-ratio))
        if not isfinite(envelope) or not envelope > 0:
            continue
        limit = entry+max(0., log(envelope)-log(gap))/rate+period
        if isfinite(limit):
            check.update(status="exit", limit_s=float(limit), envelope_K=float(envelope))
            if out["limit_s"] is None or limit < out["limit_s"]:
                out.update(status="exit", limit_s=float(limit))
    return out
