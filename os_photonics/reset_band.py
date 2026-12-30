"""Uniform interpolation bounds for normalized detector time constants."""
import numpy as np
from .cooling_points import reset_weight


def enclose(*, prepared, history, gates, offsets_s, tau_s, panels, padding_K=0.):
    """Enclose the grouped finite-pulse readout over a positive tau interval."""
    low, high = map(float, tau_s)
    if (not 0 < low <= high < np.inf or type(panels) is not int or panels <= 0
            or not 0 <= padding_K < np.inf):
        raise ValueError("invalid detector interval, panel count or padding")
    rates, rows = prepared["rates"], prepared["rows"]
    pulses, windows, delays = [np.asarray(x, float) for x in (history, gates, offsets_s)]
    if (delays.shape != (len(rows),) or pulses.ndim != 2 or not len(pulses)
            or pulses.shape[1] != 3 or windows.ndim != 2 or not len(windows)
            or windows.shape[1] != 2 or np.any(pulses[:, 1] <= pulses[:, 0])
            or np.any(windows[:, 0] <= 0)
            or not all(np.all((x >= 0) & (x < np.inf)) for x in (pulses, windows, delays))):
        raise ValueError("invalid pulses, windows or offsets")
    load = sum(g*np.exp(-a*rates)*(-np.expm1(-(b-a)*rates)) for a, b, g in pulses)
    n = prepared["order"]
    gain = pulses[:, 2].sum()*prepared["source_scale"]
    lower, upper, interpolation, tails = [], [], [], []
    for start, width in windows:
        amp = rows*load*np.exp(-(start+delays[:, None])*rates)
        if width:
            edges = np.linspace(width/high, width/low, panels+1)
            data = np.array([amp@reset_weight(rates*width, z) for z in edges])
            # Under exp(z*t) weighting on [0,1], second derivative is
            # Cov(T,(t-E[t])^2). Bound the range of T by modal variation.
            variation = abs(amp)@(-np.expm1(-rates*width))
            rem = variation*np.max(np.diff(edges))**2/32
        else:
            data = amp.sum(axis=1, keepdims=True).T
            rem = np.zeros(len(rows))
        z = 4*rates[0]*(start+delays)
        tail = (56/np.pi**2)*np.exp(np.maximum(-700., -z*n*n))/(-np.expm1(-z*(2*n+1)))*gain
        if gain and np.any(tail <= 0):
            raise ArithmeticError("unresolved shell tail")
        err = rem+tail+padding_K
        lower.append(data.min(axis=0)-err)
        upper.append(data.max(axis=0)+err)
        interpolation.append(rem)
        tails.append(tail)
    if not np.isfinite([lower, upper]).all():
        raise ArithmeticError("unresolved detector interval")
    return dict(lower_K=np.array(lower), upper_K=np.array(upper),
                interpolation_K=np.array(interpolation), tail_K=np.array(tails))
