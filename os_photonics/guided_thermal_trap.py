"""Continuous necessary temperature range for sinusoidally heated film orbits."""
from .guided_green_bound import green_bound
from .film_loads import _finite


def _surface(thermal, source, frequency_Hz, *, decay=0.):
    """Front temperature rise per incident watt, DC and positive harmonic.

    source is a vector of integrated absorbed fractions on equal segments.
    """
    import numpy as np
    cap = thermal["cap"]
    area = thermal["area_m2"]
    rf = cap["thickness_m"]/(area*cap["conductivity_W_mK"])
    cf = cap["thickness_m"]*area*cap["capacity_J_m3K"]
    rs = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    cs = thermal["height_m"]*area*thermal["capacity_J_m3K"]
    rc = cap["contact_m2K_W"]/area
    n = len(source)
    remaining = 1-(np.arange(n)+.5)/n
    dc = (rs+rc+rf*remaining) @ source
    if frequency_Hz == 0 and not decay:
        return float(dc), complex(dc)
    s = 2j*np.pi*frequency_Hz-decay
    v = np.sqrt(s*rs*cs)
    rear = rc+rs*np.tanh(v)/v
    u = np.sqrt(s*rf*cf)
    # Propagate a unit source from each segment to the rear. Integrate
    # the two hyperbolic functions exactly over the segment.
    factor = np.sinh(u/(2*n))/(u/(2*n))
    weights = factor*(rear*np.cosh(u*remaining)+rf*np.sinh(u*remaining)/u)
    denominator = np.cosh(u)+rear*s*cf*np.sinh(u)/u
    return float(dc), complex((weights @ source)/denominator)


def thermal_trap(*, pump, thermal, bath_K, incident_W, peak_W, frequency_Hz, segments, rounds, guard_K):
    """Intersect necessary temperature ranges for an in-range periodic orbit."""
    import numpy as np
    if (not all(_finite(x) for x in (bath_K, incident_W, peak_W, frequency_Hz, guard_K))
            or not 0 <= peak_W <= incident_W or frequency_Hz < 0 or (peak_W and frequency_Hz == 0)
            or type(rounds) is not int or rounds < 1 or guard_K <= 0
            or not pump["valid_K"][0] <= bath_K <= pump["valid_K"][1]):
        raise ValueError("check drive, bath temperature, rounds and margin")
    lo, hi = pump["valid_K"]
    cap = thermal["cap"]
    rear = (thermal["height_m"]/thermal["conductivity_W_mK"]+cap["contact_m2K_W"])/thermal["area_m2"]
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    history = []
    for _ in range(rounds):
        row = green_bound(pump=pump, thermal=thermal, interval_K=[float(lo), float(hi)], segments=segments)
        if row["status"] != "computed":
            return dict(status=row["status"], history=history)
        indices = complex(*pump["n"])+slope*(np.array([lo, hi])-pump["reference_K"])
        lower = 2*b*min(indices.real)*min(indices.imag)*row["field_lower"]**2/segments
        upper = 2*b*max(indices.real)*max(indices.imag)*row["field_upper"]**2/segments
        a, z = _surface(thermal, lower, frequency_Hz)
        c, w = _surface(thermal, upper, frequency_Hz)
        # A constant minimum source bounds the film from below, even
        # at the rear. A constant maximum source bounds every depth above.
        bottom = bath_K+(incident_W-peak_W)*rear*sum(lower)
        top = bath_K+(incident_W+peak_W)*c
        peak = (bath_K+incident_W*a+peak_W*abs(z), bath_K+incident_W*c+peak_W*abs(w))
        if not np.isfinite([bottom, top, *peak]).all():
            return dict(status="unresolved_numerical", history=history)
        history.append(dict(input_K=[lo, hi], film_K=[bottom, top], front_peak_K=peak))
        gap = max(peak[0]-hi, lo-top)
        if gap > 0:
            return dict(status="excluded" if gap > guard_K else "unresolved_gap", history=history)
        lo, hi = max(lo, bottom), min(hi, top)
    return dict(status="unresolved_overlap", history=history)
