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
    if (not _finite(initial_K) or initial_K < 0 or not isinstance(rates_per_s, (tuple, list))
            or not rates_per_s or not all(_finite(r) and r > 0 for r in rates_per_s)):
        raise ValueError("provide a nonnegative perturbation and positive decay rates")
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
