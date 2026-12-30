"""Polynomial contrast and two-arm phase uncertainty. Requires NumPy."""
import numpy as np


def phase_bounds(samples, center_rad, half_width_rad):
    """Component extrema for quadratic observables of E0 + exp(i phi) E1.

    First axis samples phases 0, pi/2, pi, 3pi/2. Returns low and high.
    """
    values = np.asarray(samples, float)
    if (not values.ndim or len(values) != 4 or not np.isfinite(values).all()
            or not np.isfinite(center_rad) or not 0 <= half_width_rad < np.inf):
        raise ValueError("expected finite quadratures, center and nonnegative width")
    offset = values.mean(axis=0)
    a, b = (values[:2]-values[2:])/2
    amplitude = np.hypot(a, b)
    delta = center_rad-np.arctan2(b, a)
    d = np.abs(np.arctan2(np.sin(delta), np.cos(delta)))
    lo = offset+amplitude*np.cos(np.minimum(np.pi, d+half_width_rad))
    hi = offset+amplitude*np.cos(np.maximum(0, d-half_width_rad))
    if not np.isfinite([lo, hi]).all():
        raise ArithmeticError("nonfinite phase bounds")
    return np.stack([lo, hi])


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


def fit_extrema(samples, windows, target, scale, *, tolerance, max_splits):
    """Enclose the best worst scaled endpoint error under one material fraction.

    windows lists center and half width in radians. target has axes
    (window, endpoint, ...). Give positive scales matching the trailing
    dimensions. Bounds are for the polynomial model in exact arithmetic.
    """
    import heapq
    controls = _controls(samples)
    arcs = np.asarray(windows, float)
    readings = np.asarray(target, float)
    unit = np.asarray(scale, float)
    if (arcs.ndim != 2 or arcs.shape[1] != 2 or not len(arcs)
            or readings.shape != (len(arcs), 2)+controls.shape[2:]
            or unit.shape != controls.shape[2:] or not np.all(unit > 0)
            or not all(np.isfinite(v).all() for v in (arcs, readings, unit))
            or not 0 <= tolerance < np.inf or type(max_splits) is not int or max_splits < 0):
        raise ValueError("expected finite windows, extrema, positive scales and split budget")
    queue = []
    best, witness = np.inf, None

    def add(left, right, block):
        nonlocal best, witness
        levels = [block]
        for _ in range(4):
            a = levels[-1]
            levels.append(.5*a[:-1]+.5*a[1:])
        mid = levels[-1][0]
        residual, lower = [], []
        for arc, reading in zip(arcs, readings):
            diff = phase_bounds(mid, *arc)-reading
            lo, hi = phase_bounds((block-mid).swapaxes(0, 1), *arc)
            residual.append(np.max(abs(diff)/unit))
            lower.append(np.max(np.maximum(diff+lo.min(axis=0),
                                           -diff-hi.max(axis=0))/unit))
        value = max(residual)
        if not np.isfinite(value):
            raise ArithmeticError("nonfinite scaled error")
        if value < best:
            best, witness = value, .5*(left+right)
        heapq.heappush(queue, (max(0., max(lower)), left, right, levels))

    add(0., 1., controls)
    splits = 0
    while splits < max_splits and best-queue[0][0] > tolerance:
        priority, a, b, levels = heapq.heappop(queue)
        mid = .5*(a+b)
        if not a < mid < b:
            heapq.heappush(queue, (priority, a, b, levels))
            break
        add(a, mid, np.stack([row[0] for row in levels]))
        add(mid, b, np.stack([row[-1] for row in reversed(levels)]))
        splits += 1
    lower = float(queue[0][0])
    return dict(lower=lower, upper=float(best), fraction=witness, splits=splits,
                resolved=bool(0 <= best-lower <= tolerance))


def _pair_limit(block, reading, unit, center, width):
    """Cancel each pair's center-phase material secant before bounding."""
    values = ((block-reading)/unit).reshape(5, 4, -1)
    secant = phase_bounds(values[-1]-values[0], center, 0.)[0]
    i, j = np.triu_indices(len(secant), 1)
    norm = abs(secant[i])+abs(secant[j])
    active = norm > 0
    if not active.any():
        return 0.
    i, j = i[active], j[active]
    left, right = secant[j]/norm[active], -secant[i]/norm[active]
    combined = values[:, :, i]*left+values[:, :, j]*right
    lo, hi = phase_bounds(combined.swapaxes(0, 1), center, width)
    return max(lo.min(axis=0).max(), -hi.max(axis=0).min())


def fit_frames(samples, phases, target, scale, *, offset_rad, tolerance, max_splits,
               pair_support=False):
    """Fit one shared phase offset and one material fraction to finite readings.

    offset_rad gives low and high in radians. Target has a leading frame
    axis followed by the observable axes matching scale. Return an outer
    lower limit and an attained upper limit on the minimax scaled error.
    Use pair_support to include lower bounds from pairs of outputs within
    each frame. Assumptions and numerical limits as for fit_extrema.
    """
    import heapq
    controls = _controls(samples)
    readings = np.asarray(target, float)
    unit = np.asarray(scale, float)
    angles = np.asarray(phases, float)
    offsets = np.asarray(offset_rad, float)
    if (type(pair_support) is not bool or angles.ndim != 1 or not angles.size or offsets.shape != (2,)
            or offsets[0] > offsets[1] or not np.all(unit > 0)
            or unit.shape != controls.shape[2:] or readings.shape != angles.shape+unit.shape
            or not all(np.isfinite(v).all() for v in (angles, offsets, readings, unit))
            or not 0 <= tolerance < np.inf or type(max_splits) is not int or max_splits < 0):
        raise ValueError("expected finite phases, offsets, readings, scales and budget")
    queue = []
    best = np.inf
    witness = None

    def add(left, right, start, end, block):
        nonlocal best, witness
        levels = [block]
        for _ in range(4):
            a = levels[-1]
            levels.append(.5*a[:-1]+.5*a[1:])
        center = .5*start+.5*end
        width = .5*end-.5*start
        phase_span, contrast_span, value, lower = 0., 0., 0., 0.
        for angle, reading in zip(angles, readings):
            lo, hi = phase_bounds(block.swapaxes(0, 1), center+angle, width)
            lower = max(lower, np.max(np.maximum(lo.min(axis=0)-reading,
                                                  reading-hi.max(axis=0))/unit))
            if pair_support:
                lower = max(lower, _pair_limit(block, reading, unit, center+angle, width))
            mid = phase_bounds(levels[-1][0], center+angle, 0.)[0]
            value = max(value, np.max(abs(mid-reading)/unit))
            phase_span = max(phase_span, np.max((hi-lo)/unit))
            contrast_span = max(contrast_span, np.max(np.ptp(lo, axis=0)/unit),
                                np.max(np.ptp(hi, axis=0)/unit))
        if not np.isfinite([lower, value, phase_span, contrast_span]).all():
            raise ArithmeticError("nonfinite scaled error or span")
        if value < best:
            best, witness = value, (.5*(left+right), float(center))
        heapq.heappush(queue, (lower, left, right, start, end, phase_span > contrast_span, levels))

    add(0., 1., *offsets, controls)
    splits = 0
    while splits < max_splits and best-queue[0][0] > tolerance:
        priority, a, b, start, end, phase, levels = queue[0]
        mid, center = .5*(a+b), .5*start+.5*end
        if phase and start < center < end:
            heapq.heappop(queue)
            add(a, b, start, center, levels[0])
            add(a, b, center, end, levels[0])
        elif a < mid < b:
            heapq.heappop(queue)
            add(a, mid, start, end, np.stack([row[0] for row in levels]))
            add(mid, b, start, end, np.stack([row[-1] for row in reversed(levels)]))
        else:
            break
        splits += 1
    lower = float(queue[0][0])
    return dict(lower=lower, upper=float(best), fraction=witness[0], offset_rad=witness[1],
                splits=splits, resolved=bool(0 <= best-lower <= tolerance))
