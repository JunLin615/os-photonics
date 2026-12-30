"""Continuous thermal comparison with depth-dependent material intervals."""
from .film_loads import _finite
from .guided_green_bound import _validate
from .guided_thermal_trap import _surface


def _waves(index, b, exterior, *, tangent=False):
    """Fundamental solution outgoing at the starting boundary, E'=-i b n_ext."""
    import numpy as np
    w = b*index
    h = .5/len(index)
    c, s = np.cos(w*h), np.sin(w*h)
    value, slope = 1., -1j*b*exterior
    mid = np.empty_like(w)
    derivative = np.empty_like(w)
    for j, k in enumerate(w):
        a = mid[j] = value*c[j]+slope*s[j]/k
        d = derivative[j] = slope*c[j]-k*value*s[j]
        value = a*c[j]+d*s[j]/k
        slope = d*c[j]-k*a*s[j]
    # Compare the complex tangent line with its closest point to zero.
    norm = abs(derivative)**2
    offset = np.divide(-(mid.conj()*derivative).real, norm, out=np.zeros_like(norm), where=norm > 0)
    error = .5*abs(w*h)**2*np.cosh(abs(w.imag)*h)*(abs(mid)+abs(derivative/w))
    lower = np.maximum(0., abs(mid+np.clip(offset, -h, h)*derivative)-error)
    upper = np.maximum(abs(mid+h*derivative), abs(mid-h*derivative))+error
    if tangent:
        prime = (abs(derivative)+abs(w*mid))*np.cosh(abs(w.imag)*h)
        return value, slope, mid, derivative, upper, prime
    return value, slope, lower, upper


def _source(pump, low, high, *, second=False):
    """Per segment integrated fractions and absolute sensitivity per kelvin."""
    import numpy as np
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+slope*(.5*(low+high)-pump["reference_K"])
    half = .5*(high-low)
    span = abs(slope)*half
    change = span*(2*abs(index)+span)
    _, _, _, left = _waves(index, b, 1.)
    v, d, minimum, right = _waves(index[::-1], b, pump["substrate_n"])
    right = right[::-1]
    wronskian = abs(1j*b*v-d)
    n = len(index)
    i = np.arange(n)
    kernel = (b*b/(n*wronskian)*left[np.minimum.outer(i, i)]*right[np.maximum.outer(i, i)])
    op = kernel*change
    if not np.max(op.sum(axis=1)) < 1:
        return None
    inverse = np.linalg.inv(np.eye(n)-op)
    field = inverse @ (2*b*right/wronskian)
    lower = np.maximum(0., 2*b*minimum[::-1]/wronskian-op @ field)
    mod = 2*(abs(index)+span)*abs(slope)
    indirect = inverse @ (kernel @ (mod*field))
    real = abs(slope.real)*half
    imag = abs(slope.imag)*half
    small = 2*(index.real-real)*(index.imag-imag)
    large = 2*(index.real+real)*(index.imag+imag)
    direct = abs((2*index*slope).imag)+2*span*abs(slope)
    sensitivity = direct*field**2+2*large*field*indirect
    out = [small*lower**2, large*field**2, sensitivity]
    if second:
        # Two differentiations of the Helmholtz equation along any
        # temperature direction with uniform norm <= 1 K.
        field2 = inverse @ (kernel @ (2*abs(slope)**2*field+2*mod*indirect))
        out.append(abs((2*slope**2).imag)*field**2+4*direct*field*indirect
                   +2*large*(indirect**2+field*field2))
    return b/n*np.array(out)


def _profile(thermal, source, frequency_Hz, *, decay=0.):
    """DC and harmonic film temperatures at the edges, plus curvature errors."""
    import numpy as np
    cap, area = thermal["cap"], thermal["area_m2"]
    r = cap["thickness_m"]/(area*cap["conductivity_W_mK"])
    c = cap["thickness_m"]*area*cap["capacity_J_m3K"]
    n = len(source)
    top, amplitude = _surface(thermal, source, frequency_Hz, decay=decay)
    flux = np.r_[0., np.cumsum(source)]
    dc = top-np.r_[0., np.cumsum(.5*r/n*(flux[:-1]+flux[1:]))]
    dc_error = r*source/(8*n)
    if not frequency_Hz and not decay:
        return dc, dc.astype(complex), dc_error, dc_error
    s = 2j*np.pi*frequency_Hz-decay
    u = np.sqrt(s*r*c)/n
    co = np.cosh(u)
    si = np.sinh(u)/u
    shift = .5*(np.sinh(u/2)/(u/2))**2
    wave = np.empty(n+1, complex)
    wave[0] = amplitude
    flow = 0j
    for j, q in enumerate(source):
        wave[j+1] = co*wave[j]-r/n*(si*flow+shift*q)
        flow = co*flow+si*(q-s*c/n*wave[j])
    # Positivity bounds |harmonic| by the DC response throughout.
    # For an exponential shift the caller must first verify decay*memory < 1.
    limit = abs(_surface(thermal, source, 0., decay=decay)[1]) if decay else top
    return dc, wave, dc_error, dc_error+abs(s)*c*r*limit/(8*n*n)


def _range(thermal, source, frequency, mean, peak):
    import numpy as np
    dc, wave, a, b = _profile(thermal, source, frequency)
    low, high = mean*dc-peak*abs(wave), mean*dc+peak*abs(wave)
    err = mean*a+peak*b
    return (np.minimum(low[:-1], low[1:])-err,
            np.maximum(high[:-1], high[1:])+err, high[0])


def depth_trap(*, pump, thermal, bath_K, incident_W, peak_W, frequency_Hz, segments,
               rounds, guard_K, expansion_K):
    """Test all in-range solutions, then a local self-map in an expanded box."""
    return _depth(0., pump=pump, thermal=thermal, bath_K=bath_K, incident_W=incident_W, peak_W=peak_W,
                  frequency_Hz=frequency_Hz, segments=segments, rounds=rounds,
                  guard_K=guard_K, expansion_K=expansion_K)


def _depth(power_error, /, *, pump, thermal, bath_K, incident_W, peak_W, frequency_Hz, segments,
           rounds, guard_K, expansion_K, history_pad_K=0.):
    import numpy as np
    if not _finite(history_pad_K) or history_pad_K < 0:
        raise ValueError("history allowance must be nonnegative")
    if (not all(_finite(v) for v in (bath_K, incident_W, peak_W, frequency_Hz, guard_K, expansion_K))
            or not 0 <= peak_W <= incident_W-power_error or frequency_Hz < 0 or (peak_W and frequency_Hz == 0)
            or type(rounds) is not int or rounds < 1 or not expansion_K > guard_K > 0
            or not pump["valid_K"][0] <= bath_K <= pump["valid_K"][1]):
        raise ValueError("check drive, bath, steps and margins")
    _validate(pump, thermal, [bath_K, bath_K], segments)
    lo, hi = pump["valid_K"]
    low, high = (np.full(segments, t, float) for t in (lo, hi))
    history = []

    def image(a, z):
        q = _source(pump, a, z)
        if q is None:
            return None
        lower = _range(thermal, q[0], frequency_Hz, incident_W-power_error, peak_W)
        upper = _range(thermal, q[1], frequency_Hz, incident_W+power_error, peak_W)
        derivative = _range(thermal, q[2], frequency_Hz, incident_W+power_error, peak_W)
        return dict(low_K=lower[0]+bath_K-history_pad_K, high_K=upper[1]+bath_K+history_pad_K,
                    front_peak_K=[lower[2]+bath_K-history_pad_K, upper[2]+bath_K+history_pad_K],
                    ratio=max(derivative[1]))

    for step in range(rounds+1):
        if step == rounds:
            low, high = np.maximum(lo, low-expansion_K), np.minimum(hi, high+expansion_K)
        row = image(low, high)
        if row is None:
            return dict(status="unresolved_inverse", history=history)
        if not np.isfinite([*row["low_K"], *row["high_K"], *row["front_peak_K"], row["ratio"]]).all():
            return dict(status="unresolved_numerical", history=history)
        if step == rounds:
            margin = min(min(row["low_K"]-low), min(high-row["high_K"]))
            unique = margin > guard_K and row["ratio"] < 1.
            return dict(status="unique_in_box" if unique else "unresolved_overlap",
                        history=history, margin_K=margin, low_K=low, high_K=high, image=row)
        history.append(row)
        gap = max(max(row["low_K"]-high), max(low-row["high_K"]), row["front_peak_K"][0]-high[0])
        if gap > 0:
            return dict(status="excluded" if gap > guard_K else "unresolved_gap", history=history, gap_K=gap)
        low, high = np.maximum(low, row["low_K"]), np.minimum(high, row["high_K"])
