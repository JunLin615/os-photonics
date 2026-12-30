"""Mean steady rise in rectangular receivers separated in depth from heat sources."""
import numpy as np


def _intervals(boxes, length):
    a = np.asarray(boxes, float)
    if (a.ndim != 3 or a.shape[1:] != (3, 2) or not len(a)
            or not np.isfinite(a).all() or np.any(a < 0) or np.any(a > length)
            or not np.all(a[:, :, 0] < a[:, :, 1])):
        raise ValueError("use covered, positive-width rectangular boxes")
    scaled = a/length
    if np.any(scaled[:, :, 0] >= scaled[:, :, 1]):
        raise ArithmeticError("unresolved normalized width")
    return scaled


def _lateral(boxes, frequencies):
    x = boxes[:, :2]
    return (np.cos(np.pi*x.mean(axis=2)[..., None]*frequencies)
            *np.sinc((x[:, :, 1]-x[:, :, 0])[..., None]*frequencies/2))


def _green(q, low, high):
    # sinh(q z_low) cosh(q (1-z_high))/(q cosh(q)), averaged on two intervals.
    a, b = low
    c, d = high
    v = q.copy()
    v[0, 0] = 1.
    result = np.exp(-v*(c-b))*(-np.expm1(-v*(a+b)))*(1+np.exp(-v*(2-c-d)))
    result /= 2*v*(1+np.exp(-2*v))
    for width in (b-a, d-c):
        result *= -np.expm1(-v*width)/(v*width)
    result[0, 0] = (a+b)/2
    return result


def response(*, length_m, conductivity_W_mK, sources_m, receivers_m, order):
    """Return matrices in K/W, row per receiver, column per uniform source.

    Cubic domain [0,L]^3, bath at z=0 and zero normal flux elsewhere.
    Each box gives three [min,max] intervals in meters. All source and
    receiver pairs require a positive gap in z. Tail bounds exclude
    floating-point errors. Multiply by integrated source powers in W.
    """
    if (not 0 < length_m < np.inf or not 0 < conductivity_W_mK < np.inf
            or type(order) is not int or order < 1):
        raise ValueError("invalid thermal cube or order")
    s = _intervals(sources_m, length_m)
    r = _intervals(receivers_m, length_m)
    n = np.arange(order, dtype=float)
    q = np.pi*np.hypot(n[:, None], n)
    weights = np.where(n == 0, 1., 2.)
    fs, fr = _lateral(s, n), _lateral(r, n)
    response = np.empty((len(r), len(s)))
    tail = np.empty_like(response)
    for i, u in enumerate(r):
        for j, v in enumerate(s):
            low, high = sorted((u[2], v[2]), key=lambda interval: interval[0])
            gap = high[0]-low[1]
            if gap <= 0:
                raise ValueError("source and receiver must be separated in depth")
            x, y = fr[i]*fs[j]*weights
            response[i, j] = x@_green(q, low, high)@y
            # max(m,n)=k has 2k+1 terms, each bounded by 4 exp(-pi k gap)/(pi k).
            tail[i, j] = (12/np.pi)*np.exp(-np.pi*order*gap)/(-np.expm1(-np.pi*gap))
    scale = length_m*conductivity_W_mK
    if not 0 < scale < np.inf:
        raise ArithmeticError("unresolved thermal scale")
    response /= scale
    tail /= scale
    if not np.isfinite(response).all() or not np.isfinite(tail).all() or np.any(tail <= 0):
        raise ArithmeticError("unresolved thermal response")
    return dict(response_K_W=response, tail_K_W=tail)
