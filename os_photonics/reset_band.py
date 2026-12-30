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


def clock_band(*, prepared, history, gates, offsets_s, tau_s, panels, clock, clock_panels,
               padding_K=0.):
    """Scale pulse, gate and delay times together, keeping detector tau independent."""
    start, end = map(float, clock)
    if not 0 < start <= end < np.inf or type(clock_panels) is not int or clock_panels < 1:
        raise ValueError("expected positive clock interval and subdivision count")
    f = np.linspace(start, end, clock_panels+1)
    pulses, windows, delays = [np.asarray(x, float) for x in (history, gates, offsets_s)]
    if pulses.ndim != 2 or pulses.shape[1] != 3:
        raise ValueError("expected pulse triples")
    low, high = np.inf, -np.inf
    tau_error, tail_error = 0., 0.
    for factor in f:
        v = enclose(prepared=prepared, history=pulses*[factor, factor, 1.],
                    gates=windows*factor, offsets_s=delays*factor,
                    tau_s=tau_s, panels=panels, padding_K=padding_K)
        low = np.minimum(low, v["lower_K"])
        high = np.maximum(high, v["upper_K"])
        tau_error = np.maximum(tau_error, v["interpolation_K"])
        tail_error = np.maximum(tail_error, v["tail_K"])
    rates = prepared["rates"]
    amp = abs(prepared["rows"])
    errors = []
    for t, w in windows:
        # Bound derivatives of the finite sum T at fixed normalized time.
        h0, h1, h2 = 0., 0., 0.
        for a, b, g in pulses:
            for edge in (a, b):
                q = (t+delays[:, None]+edge)*rates
                weight = g*amp*np.exp(-start*q)
                upper = q+w*rates
                h0 += weight.sum(axis=1)
                h1 += (weight*upper).sum(axis=1)
                h2 += (weight*upper**2).sum(axis=1)
        beta = w/tau_s[0]
        curvature = h2+beta*h1+beta**2*h0/2
        errors.append(curvature*np.max(np.diff(f))**2/8)
    clock_error = np.array(errors)
    if not np.isfinite(clock_error).all():
        raise ArithmeticError("unresolved time derivative")
    return dict(lower_K=low-clock_error, upper_K=high+clock_error,
                clock_error_K=clock_error, detector_error_K=tau_error, tail_K=tail_error)
