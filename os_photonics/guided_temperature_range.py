"""Continuous extrema of a retained Fourier and Chebyshev temperature polynomial."""
from .guided_depth_cycle import _grid
from .film_loads import _finite


def extrema(*, rise_fourier_K, bath_K, segments):
    """Enclose each extremum from a rectangular angle grid and curvature limits."""
    import numpy as np
    rise = np.asarray(rise_fourier_K)
    if (rise.ndim != 2 or rise.shape[0] < 1 or rise.shape[1] < 3
            or rise.dtype.kind not in "iufc" or not np.isfinite(rise).all()
            or np.any(rise[0].imag != 0) or not _finite(bath_K) or bath_K <= 0
            or type(segments) is not int or segments < 1):
        raise ValueError("need finite coefficients with real DC, positive bath and grid size")
    degree = rise.shape[1]-1
    orders = np.arange(len(rise))
    modes = np.arange(degree+1)
    coeff = rise @ _grid(degree)[1].T
    coeff[1:] *= 2.
    phase = np.arange(segments)*2*np.pi/segments
    angle = np.arange(segments+1)*np.pi/segments
    grid = bath_K+(np.exp(1j*np.outer(phase, orders)) @ coeff).real @ np.cos(np.outer(modes, angle))
    # Bilinear interpolation is a contraction in the sup norm.
    # Bound its error successively in each of the angular variables.
    radius = np.sum(abs(coeff)*((2*orders[:, None])**2+modes**2))*(np.pi/segments)**2/8
    if not np.isfinite(grid).all() or not np.isfinite(radius):
        raise ArithmeticError("unresolved extrema")

    def point(index):
        i, k = np.unravel_index(index, grid.shape)
        return dict(temperature_K=float(grid[i, k]), cycles=i/segments,
                    depth_fraction=float((1-np.cos(angle[k]))/2))

    return dict(minimum_K=[float(grid.min()-radius), float(grid.min())],
                maximum_K=[float(grid.max()), float(grid.max()+radius)],
                low_sample=point(grid.argmin()), high_sample=point(grid.argmax()))


def screened_cycle(*, segments, guard_K, **settings):
    """Repeat the depth iteration with a curvature screen on every update.

    Requires a strictly positive guard inside the material range.
    The first optical evaluation is at the supplied bath temperature.
    """
    from .guided_depth_cycle import _iterate
    if not _finite(guard_K) or guard_K <= 0:
        raise ValueError("need a positive temperature guard")

    def screen(updated, bath, lo, hi):
        row = extrema(rise_fourier_K=updated, bath_K=bath, segments=segments)
        a, b = row["minimum_K"]
        c, d = row["maximum_K"]
        outside = a <= lo+guard_K or d >= hi-guard_K
        violation = b < lo-guard_K or c > hi+guard_K
        return outside, dict(extrema=row, sampled_violation=violation)

    return _iterate(**settings, screen=screen)
