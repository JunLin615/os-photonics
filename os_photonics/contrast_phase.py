"""Polynomial contrast and two-arm phase uncertainty. Requires NumPy and SciPy."""
import numpy as np
from .green_jones import phase_bounds


def _basis(t):
    t = np.asarray(t)[..., None]
    j = np.arange(5)
    return [1, 4, 6, 4, 1]*t**j*(1-t)**(4-j)


def _controls(samples):
    raw = np.asarray(samples)
    if (raw.shape[:2] != (5, 4) or raw.dtype.kind not in "fiu"
            or not np.isfinite(raw).all() or not raw.size):
        raise ValueError("need five finite real arrays of four phase quadratures")
    matrix = _basis(np.linspace(0, 1, 5))
    return np.linalg.solve(matrix, raw.astype(float).reshape(5, -1)).reshape(raw.shape)


def evaluate(samples, fraction):
    """Interpolate the four quadratures at a normalized material fraction in [0,1]."""
    if not np.isscalar(fraction) or not 0 <= fraction <= 1:
        raise ValueError("expected a fraction in [0,1]")
    return np.tensordot(_basis(fraction), _controls(samples), axes=1)


def bounds(samples, center_rad, half_width_rad, *, depth):
    """Outer and inner extrema for quartic observables of two coherent arms.

    Supply first-axis samples at normalized material fractions 0,1/4,1/2,3/4,1.
    The second axis lists phases 0,pi/2,pi,3pi/2. Remaining dimensions
    are independent real observables. Assumes a quadratic dependence of
    each field on ONE affine material parameter. No rounding enclosure.
    """
    controls = _pieces(samples, depth)
    low, high = phase_bounds(np.moveaxis(controls, 2, 0), center_rad, half_width_rad)
    outer = np.stack([low.min(axis=(0, 1)), high.max(axis=(0, 1))])
    inner = np.stack([low[:, ::4].min(axis=(0, 1)), high[:, ::4].max(axis=(0, 1))])
    return dict(outer=outer, inner=inner, pieces=len(controls))


def _pieces(samples, depth):
    if type(depth) is not int or depth < 0:
        raise ValueError("expected a nonnegative subdivision depth")
    controls = _controls(samples)[None, ...]
    for _ in range(depth):
        rows = [controls]
        for _stage in range(4):
            a = rows[-1]
            rows.append(.5*a[:, :-1]+.5*a[:, 1:])
        left = np.stack([a[:, 0] for a in rows], axis=1)
        right = np.stack([a[:, -1] for a in reversed(rows)], axis=1)
        controls = np.stack([left, right], axis=1).reshape((-1,)+left.shape[1:])
    return controls


def paired_bounds(samples, center_rad, half_width_rad, *, depth):
    """Joint extrema for two independent material coordinates and one phase.

    Supply (5,5,4,...) real samples. Both first axes use equally spaced
    parameters from low to high, the third uses phase quadratures as in
    bounds(). Assumes degree <=4 in each material coordinate. The number
    of rectangles grows as 4**depth. Arithmetic is floating point.
    """
    data = np.asarray(samples)
    if data.shape[:3] != (5, 5, 4):
        raise ValueError("expected a 5 by 5 table of phase quadratures")
    # Keep phase immediately after the active material index for _pieces.
    first = _pieces(data.swapaxes(1, 2), depth)  # patch, i, phase, j, ...
    second = _pieces(np.moveaxis(first, (3, 2), (0, 1)), depth)
    # phase, second patch, j, first patch, i, ...
    lo, hi = phase_bounds(np.moveaxis(second, 2, 0), center_rad, half_width_rad)
    axes = (0, 1, 2, 3)
    outer = np.stack([lo.min(axis=axes), hi.max(axis=axes)])
    inner = np.stack([lo[:, ::4, :, ::4].min(axis=axes),
                      hi[:, ::4, :, ::4].max(axis=axes)])
    return dict(outer=outer, inner=inner, pieces=len(first)*len(second))


def endpoint_boxes(samples, center_rad, half_width_rad, *, depth):
    """Bound each phase minimum and maximum separately on each material piece.

    Return normalized [low, high] fractions and arrays with axes
    (piece, phase endpoint, ...). Same assumptions as bounds().
    """
    controls = _pieces(samples, depth)
    # Bound changes from the left endpoint at the SAME phase. Each
    # pointwise inequality is preserved by taking either min or max.
    anchor = phase_bounds(np.moveaxis(controls[:, 0], 1, 0), center_rad, half_width_rad)
    low, high = phase_bounds(np.moveaxis(controls-controls[:, :1], 2, 0),
                             center_rad, half_width_rad)
    edges = np.linspace(0, 1, len(controls)+1)
    return dict(fractions=np.column_stack([edges[:-1], edges[1:]]),
                lower=np.moveaxis(anchor+low.min(axis=1), 0, 1),
                upper=np.moveaxis(anchor+high.max(axis=1), 0, 1))
