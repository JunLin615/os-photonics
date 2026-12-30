"""Mean temperatures after abruptly switching off a steady heat load."""
import numpy as np
from .thermal_receiver import _intervals, _lateral


def _basis(boxes, n):
    x, y = _lateral(boxes, n).transpose(1, 0, 2)
    z = boxes[:, 2]
    depth = (np.sin(np.pi*z.mean(axis=1)[:, None]*(n+.5))
             * np.sinc((z[:, 1]-z[:, 0])[:, None]*(n+.5)/2))
    return x, y, depth


def response(*, length_m, conductivity_W_mK, capacity_J_m3K,
             sources_m, receivers_m, order, time_s):
    """K/W per pre-switch power, one row per receiver, one column per source.

    Uniform boxes in [0,L]^3. Bath at z=0, all other faces insulated.
    Instantaneous sample at positive time after steady heating stops.
    Tail bounds cover series truncation only.
    """
    if (not all(0 < v < np.inf for v in (length_m, conductivity_W_mK, capacity_J_m3K, time_s))
            or type(order) is not int or order < 1):
        raise ValueError("invalid thermal cube, time or order")
    src = _intervals(sources_m, length_m)
    rec = _intervals(receivers_m, length_m)
    scale = length_m*conductivity_W_mK
    theta = (conductivity_W_mK/capacity_J_m3K)*(time_s/length_m)/length_m
    if not 0 < theta < np.inf or not 0 < scale < np.inf:
        raise ArithmeticError("unresolved thermal scale")
    n = np.arange(order, dtype=float)
    sq = np.pi**2*(n[:, None, None]**2+n[None, :, None]**2+(n+.5)**2)
    weights = np.where(n == 0, 1., 2.)
    kernel = (2*weights[:, None, None]*weights[None, :, None]*np.exp(-theta*sq))/sq
    fs = _basis(src, n)
    result = np.empty((len(rec), len(src)))
    for i, row in enumerate(zip(*_basis(rec, n))):
        x, y, z = [u*v for u, v in zip(fs, row)]
        result[i] = np.einsum("ijk,ai,aj,ak->a", kernel, x, y, z, optimize=True)/scale
    # Shell max(i,j,k)=m has <=7m² terms for m>=1, each bounded by
    # 8 exp(-theta pi² m²)/(pi² m²). Ratios decrease from shell order.
    t = theta*np.pi**2
    bound = (56/np.pi**2)*np.exp(-t*order**2)/(-np.expm1(-t*(2*order+1)))/scale
    if not 0 < bound < np.inf or not np.isfinite(result).all():
        raise ArithmeticError("unresolved response or tail")
    return dict(response_K_W=result, tail_K_W=np.full_like(result, bound))
