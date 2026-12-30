"""Steady cosine-weighted top means above point powers in a mixed cube."""
import numpy as np


def response(*, points_m, power_W, length_m, conductivity_W_mK, mode, cells=None):
    """Return K for continuous points or the discrete cell-centered network."""
    x, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (not 0 < length_m < np.inf or not 0 < conductivity_W_mK < np.inf
            or w.ndim != 1 or not w.size or x.shape != (len(w), 3)
            or not np.all((x >= 0) & (x <= length_m))
            or not np.all((w >= 0) & (w < np.inf))
            or len(mode) != 2 or any(type(i) is not int or i < 0 for i in mode)):
        raise ValueError("invalid cube, points, power or mode")
    xy = np.pi*np.array(mode, float)
    pos = x/length_m
    q = np.hypot(*xy)
    scale = q
    if cells is not None:
        if type(cells) is not int or cells <= max(mode):
            raise ValueError("mode must lie below the grid size")
        idx = np.floor(pos*cells)
        if np.any(idx >= cells) or np.max(abs(pos*cells-idx-.5)) > 1e-10:
            raise ValueError("expected cell centers")
        pos = (idx+.5)/cells
        s = np.hypot(*np.sin(xy/(2*cells)))
        q = 2*cells*np.arcsinh(s)
        scale = 2*cells*s
    z = pos[:, 2]
    depth = z if q == 0 else (np.exp(q*(z-1))*(-np.expm1(-2*q*z))
                                / ((1+np.exp(-2*q))*scale))
    factor = length_m*conductivity_W_mK
    if not 0 < factor < np.inf:
        raise ArithmeticError("unresolved thermal scale")
    result = w@(depth*np.cos(pos[:, :2]*xy).prod(axis=1))/factor
    if not np.isfinite(result):
        raise ArithmeticError("unresolved top moment")
    return float(result)
