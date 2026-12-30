"""Continuous-phase contraction estimates via a shifted thermal trace inequality."""
from math import sqrt, tanh
from .film_loads import _finite
from .guided_green_bound import green_bound


def _shifted(resistance, capacity, rate):
    u = sqrt(rate*resistance*capacity)
    return resistance*tanh(u)/u if u else resistance


def green_cycle(*, pump, thermal, interval_K, segments, incident_W, peak_W, divisions):
    """Return a conditional log-norm bound for sinusoidal illumination.

    The rate bounds apply only while all film temperatures stay within
    interval_K. The optical model assumes instantaneous response.
    """
    import numpy as np
    if (not _finite(incident_W) or not _finite(peak_W) or not 0 <= peak_W <= incident_W
            or type(divisions) is not int or divisions < 1):
        raise ValueError("check mean and peak watts and phase divisions")
    row = green_bound(pump=pump, thermal=thermal, interval_K=interval_K, segments=segments)
    if row["status"] != "computed":
        return row
    area = thermal["area_m2"]
    cap = thermal["cap"]
    film = (cap["thickness_m"]/cap["conductivity_W_mK"]+cap["contact_m2K_W"])/area
    support = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    capacity = thermal["height_m"]*thermal["capacity_J_m3K"]*area

    def upper(power):
        source = row["relative_source_per_W"]*power
        if source <= 1:
            return (source-1)/row["time_bound_s"]
        # The fraction of the original resistance left by shifting
        # is largest at the front. Both temperature factors in the
        # source form scale by at most the square root of this fraction.
        limit = (support+film)/source-film
        if limit <= 0:
            return np.inf
        low, high = 0., support/(capacity*limit**2)
        for _ in range(60):
            mid = .5*(low+high)
            if _shifted(support, capacity, mid) > limit:
                low = mid
            else:
                high = mid
        return high

    edges = np.cos(2*np.pi*np.arange(divisions)/divisions)
    light = incident_W+peak_W*np.maximum(edges, np.roll(edges, -1))
    rates = np.array([upper(power) for power in light])
    if not np.isfinite(rates).all():
        return dict(status="unresolved_shift")
    return dict(status="computed", power_upper_W=light, upper_per_s=rates,
                maximum_per_s=float(rates.max()), average_per_s=float(rates.mean()))
