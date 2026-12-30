"""Bound the temperature range of a periodically heated guided box."""
from math import isfinite, log, pi, tanh

from .film_loads import _finite, _vector


def guided_temperature(*, size_m, pump_m, dc_W, peak_W, frequency_Hz,
                       conductivity_W_mK, capacity_J_m3K, order, divisions):
    """Enclose the maximum rise over position and time for periodic diffusion.

    Apply a uniform rectangular inward flux on z=0 with total power
    dc_W+peak_W*cos(2*pi*frequency_Hz*t), otherwise insulated except
    the zero-rise rear. Use peak harmonic convention exp(+i Omega t).
    Front sample arrays are indexed [x,y], endpoints included.
    """
    import numpy as np

    if (not _vector(size_m, 3) or min(size_m) <= 0 or not all(
            _finite(v) and v > 0 for v in (conductivity_W_mK, capacity_J_m3K, frequency_Hz))
            or not _finite(dc_W) or not _finite(peak_W) or not dc_W >= peak_W >= 0
            or type(order) is not int or order < 1 or type(divisions) is not int or divisions < 1
            or not isinstance(pump_m, (list, tuple)) or len(pump_m) != 2
            or any(not _vector(r, 2) or not 0 <= r[0] < r[1] <= length
                   for r, length in zip(pump_m, size_m))):
        raise ValueError("expected a periodic nonnegative pump inside the box and positive grid sizes")
    x, y, h = size_m
    scale = h/(conductivity_W_mK*x*y)
    step = [pi*h/x, pi*h/y]
    span = [(r[1]-r[0])/length for r, length in zip(pump_m, size_m)]
    growth = [0 if tuple(pump_m[i]) == (0, size_m[i]) else 4/(pi*span[i]) for i in (0, 1)]
    n = np.arange(order+1)
    basis = np.cos(pi*np.outer(np.arange(divisions+1)/divisions, n))

    def coefficient(i):
        lo, hi = pump_m[i]
        if not growth[i]:
            return (n == 0).astype(float)
        return (1.+(n > 0))*np.sinc(n*span[i]/2)*np.cos(n*pi*(lo+hi)/(2*size_m[i]))

    amplitude = scale*np.outer(coefficient(0), coefficient(1))
    lateral = (step[0]*n[:, None])**2+(step[1]*n)**2
    curvature = (pi/divisions)**2*(n[:, None]**2+n**2)/8

    def field(power, rate):
        a = np.sqrt(lateral+rate)
        v = np.divide(np.tanh(a), a, out=np.ones_like(a), where=a != 0)
        spectral = power*amplitude*v
        return basis @ spectral @ basis.T, float(np.sum(abs(spectral)*curvature))

    dc, dc_error = field(dc_W, 0.)
    ac, ac_error = field(peak_W, 2j*pi*frequency_Hz*h*h*capacity_J_m3K/conductivity_W_mK)
    # Split the omitted modes by dominant index n>N, m<=n.
    # Sum the smaller index with H_n <= 1+log(n), then integrate
    # (1+log(n))/n² from N to infinity. Overcount diagonal terms.
    tail = scale*sum(growth[i]*(1+growth[1-i]*(2+log(order))) /
                     (order*step[i]*tanh((order+1)*step[i])) for i in (0, 1))
    mean_ac = np.sqrt(2j*pi*frequency_Hz*h*h*capacity_J_m3K/conductivity_W_mK)
    mean_peak = scale*(dc_W+peak_W*abs(np.tanh(mean_ac)/mean_ac))
    uniform = scale*(dc_W+peak_W)/(span[0]*span[1])
    sample = float(np.max(dc+abs(ac)))
    delta = tail*(dc_W+peak_W)
    lower = max(mean_peak, sample-delta)
    upper = min(uniform, sample+delta+dc_error+ac_error)
    if not any(growth):
        lower = upper = mean_peak
    if not all(map(isfinite, (lower, upper, sample, delta, dc_error, ac_error, uniform))) or lower > upper:
        raise ValueError("unresolved temperature envelope")
    return dict(peak_rise_K=[float(lower), float(upper)], mean_peak_K=float(mean_peak),
                uniform_upper_K=uniform, interpolation_K=dc_error+ac_error,
                tail_dc_K=tail*dc_W, tail_peak_K=tail*peak_W, front_dc_K=dc,
                front_peak_K=ac)
