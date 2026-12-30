"""Continuous detector readout over a box of material and timing errors."""
from itertools import product
import numpy as np
from .cooling_points import reset_weight


def _positive(pair):
    a, b = pair
    if not 0 < a <= b < np.inf:
        raise ValueError("expected ordered positive endpoints")
    return a, b


def enclose(*, prepared, history, gates, offsets_s, activation_s, initial_K,
            conductivity, capacity, clock, tau_s, panels, padding_K=0., physical=False):
    """Material and clock intervals are multipliers. Detector lifetime is absolute."""
    k0, k1 = _positive(conductivity)
    c0, c1 = _positive(capacity)
    f0, f1 = _positive(clock)
    t0, t1 = _positive(tau_s)
    rates, rows = prepared["rates"], prepared["rows"]
    p, w, delay, initial = (np.asarray(x, float) for x in (history, gates, offsets_s, initial_K))
    if (not 0 < activation_s < np.inf or type(panels) is not int or panels < 1
            or not 0 <= padding_K < np.inf or initial.shape != (len(rows),)
            or not np.isfinite(initial).all() or delay.shape != initial.shape
            or p.ndim != 2 or not len(p) or p.shape[1] != 3 or np.any(p[:, 0] >= p[:, 1])
            or w.ndim != 2 or not len(w) or w.shape[1] != 2 or np.any(w[:, 0] < activation_s)
            or not all(np.all((x >= 0) & (x < np.inf)) for x in (p, w, delay))):
        raise ValueError("invalid detector history, initial state, gates or precision")
    segments = 1 if physical else panels
    q = np.linspace(*_positive((f0*k0/c1, f1*k1/c0)), segments+1)
    h = np.linspace(*_positive((f0/t1, f1/t0)), panels+1)
    age = activation_s+delay[:, None]
    # Sum once per thermal clock at activation. Material amplitude 1/k is applied later.
    def activation(scale):
        r = scale*rates
        load = sum(g*np.exp(-a*r)*(-np.expm1(-(b-a)*r)) for a, b, g in p)
        return rows*np.exp(-age*r)*load

    # Each entry fixes the thermal scale, amplitude endpoints and detector grid.
    if physical:
        grids = [(f*k/c, k, k, f*np.linspace(1/t1, 1/t0, panels+1))
                 for k, c, f in product((k0, k1), (c0, c1), (f0, f1))]
    else:
        grids = [(scale, k0, k1, h) for scale in q]
    samples = [(scale, activation(scale), a, b, grid) for scale, a, b, grid in grids]
    n = prepared["order"]
    gain = prepared["source_scale"]*p[:, 2].sum()/k0
    x = 4*rates[0]*q[0]*age[:, 0]
    tail = (56/np.pi**2)*np.exp(np.maximum(-700., -x*n*n))/(-np.expm1(-x*(2*n+1)))*gain
    if gain and np.any(tail <= 0):
        raise ArithmeticError("unresolved shell tail")

    def window(d):
        zero = np.zeros_like(initial)
        if d == 0:
            return initial-padding_K, initial+padding_K, zero, zero, zero
        z = d*h
        lo, hi = np.inf, -np.inf
        for scale, amp, a, b, grid in samples:
            arg = d*grid[:, None]
            base = np.exp(-arg)*initial
            weights = reset_weight((d*scale*rates)[None, :], arg)*(-np.expm1(-arg))
            y = weights@amp.T
            lo = np.minimum(lo, (base+np.minimum(y/a, y/b)).min(0))
            hi = np.maximum(hi, (base+np.maximum(y/a, y/b)).max(0))
        b0, b1, b2 = 0., 0., 0.
        for a, b, g in p:
            for edge in (a, b):
                u = rates*(age+edge)
                terms = abs(rows)*(g/k0)*np.exp(-u*q[0])
                b0 += terms.sum(1)
                b1 += (terms*(u+rates*d)).sum(1)
                b2 += (terms*(u+rates*d)**2).sum(1)
        # Integrate |(z*v²-2v) exp(-z*v)| on [0,1] or extend to infinity.
        curvature = abs(initial)*np.exp(-z[0])+b0*min(1+z[-1]/3, 4/z[0]**2)
        thermal = b2*np.max(np.diff(q))**2/8
        detector = curvature*np.max(np.diff(z))**2/8
        if physical:
            # Derivatives in k, reciprocal capacity, f and reciprocal tau.
            # z * integral |d/dz (z exp(-zv))| dv <= 2, so the mixed
            # term from differentiating in f twice costs at most 4 q B1.
            u1, u2 = q[-1]*b1, q[-1]**2*b2
            thermal = ((2*b0+2*u1+u2)*((k1-k0)/k0)**2
                       +u2*((c1-c0)/c0)**2
                       +(u2+4*u1+4*b0+abs(initial)*z[-1]**2*np.exp(-z[0]))
                       *((f1-f0)/f0)**2)/8
            detector = curvature*(d*f1*np.max(np.diff(np.linspace(1/t1, 1/t0, panels+1))))**2/8
        shell = tail*(-np.expm1(-z[-1]))
        err = thermal+detector+shell+padding_K
        return lo-err, hi+err, thermal, detector, shell

    data = np.array([window(a-activation_s+b) for a, b in w])
    if not np.isfinite(data).all():
        raise ArithmeticError("unresolved detector bounds")
    return dict(zip(("lower_K", "upper_K", "thermal_error_K", "detector_error_K", "tail_K"),
                    data.transpose(1, 0, 2)))
