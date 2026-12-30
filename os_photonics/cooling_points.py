"""Aggregate optical quadrature powers before applying thermal gate kernels."""
import numpy as np
from .thermal_receiver import _intervals


def observe(*, points_m, power_W, receivers_m, gates, length_m,
            capacity_J_m3K, conductivity_W_mK, order):
    """Return gate-by-receiver arrays in K for point samples in [0,L]^3.

    As in cooling_receiver, start at steady state and switch off all
    powers at time zero. gates has rows (start, duration) in seconds.
    The shell bound excludes quadrature and floating point errors.
    """
    if (not all(0 < v < np.inf for v in (length_m, capacity_J_m3K, conductivity_W_mK))
            or type(order) is not int or order < 1):
        raise ValueError("invalid cube or order")
    p, w, t = [np.asarray(v, float) for v in (points_m, power_W, gates)]
    if (w.ndim != 1 or w.size < 1 or p.shape != (w.size, 3) or np.any(w < 0)
            or not np.isfinite(w.sum()) or not np.all((p >= 0) & (p <= length_m))
            or t.ndim != 2 or not len(t) or t.shape[1] != 2 or not np.isfinite(t).all()
            or np.any(t[:, 0] <= 0) or np.any(t[:, 1] < 0)):
        raise ValueError("expected covered points, powers and positive-start gates")
    rec = _intervals(receivers_m, length_m)
    n = np.arange(order, dtype=float)
    wave = np.pi*np.array([n, n, n+.5])
    # Accumulate the source moments in bounded chunks, reusing them at
    # all gates. The lateral product forms the rows for a depth transform.
    moments = np.zeros((order*order, order))
    for first in range(0, len(p), 256):
        sample = slice(first, first+256)
        x, y, z = (p[sample]/length_m).T[..., None]*wave[:, None, :]
        xy = np.cos(x)[:, :, None]*np.cos(y)[:, None, :]
        moments += xy.reshape(len(x), -1).T@(w[sample, None]*np.sin(z))
    q2 = wave**2
    q = q2[0, :, None, None]+q2[1, None, :, None]+q2[2]
    # Independent interval integrals via endpoint antiderivatives.
    lo, hi = rec[..., 0, None], rec[..., 1, None]
    lateral = np.ones((len(rec), 2, order))
    k = wave[:2, 1:]
    lateral[:, :, 1:] = 2*(np.sin(hi[:, :2]*k)-np.sin(lo[:, :2]*k))/((hi-lo)[:, :2]*k)
    depth = 2*(np.cos(lo[:, 2]*wave[2])-np.cos(hi[:, 2]*wave[2]))/((hi-lo)[:, 2]*wave[2])
    theta = (conductivity_W_mK/capacity_J_m3K)*(t/length_m)/length_m
    if not np.isfinite(theta).all() or np.any((theta == 0) & (t > 0)):
        raise ArithmeticError("unresolved gate")
    result = np.empty((len(t), len(rec)))
    tail = np.empty_like(result)
    scale = length_m*conductivity_W_mK
    for i, (start, width) in enumerate(theta):
        energy = moments.reshape(q.shape)*np.exp(-start*q)/(q*scale)
        if width:
            energy *= -np.expm1(-width*q)/(width*q)
        result[i] = np.einsum("ijk,ai,aj,ak->a", energy, lateral[:, 0], lateral[:, 1],
                              depth, optimize=True)
        z = start*np.pi**2
        tail[i] = (56/np.pi**2)*np.exp(-z*order**2)/(-np.expm1(-z*(2*order+1)))*w.sum()/scale
    if (not np.isfinite(result).all() or not np.isfinite(tail).all()
            or (w.sum() > 0 and np.any(tail <= 0))):
        raise ArithmeticError("unresolved cooling result")
    return dict(rise_K=result, tail_K=tail)
