"""Profile one shared heat multiplier across uncertain time scales."""
import numpy as np


def _range(model, lo, hi, pad):
    # Interval Horner in the fractional clock offset.
    a = b = model["coeff"][..., -1]
    for c in np.moveaxis(model["coeff"][..., -2::-1], -1, 0):
        products = np.stack((lo*a, lo*b, hi*a, hi*b))
        a, b = c+products.min(axis=0), c+products.max(axis=0)
    flag = model["divided"][:, None]
    a = np.where(flag, np.minimum(a/(1+lo), a/(1+hi)), a)
    b = np.where(flag, np.maximum(b/(1+lo), b/(1+hi)), b)
    # Passive sources with nonnegative pulse levels start at the bath.
    err = model["error_K"]+pad
    if not all(np.isfinite(v).all() for v in (a, b, err)) or np.any(b+err < 0):
        raise ArithmeticError("unresolved temperature interval")
    return np.maximum(0., a-err), b+err


def fit(*, model, bands_K, multiplier, resolution, max_nodes, padding_K=0.):
    """Outer boxes [clock_low, clock_high, power_low, power_high].

    bands_K matches the gate and receiver axes and adds an endpoint
    axis. Supply only training receivers in model. The multiplier is
    nonnegative. Unvisited nodes retain their parent power bounds.
    """
    values = np.asarray(bands_K, float)
    low, high = map(float, multiplier)
    if (values.shape != (*model["error_K"].shape, 2) or not np.isfinite(values).all()
            or np.any(values[..., 0] > values[..., 1]) or not 0 <= low <= high < np.inf
            or not 0 < resolution < np.inf or not 0 <= padding_K < np.inf
            or type(max_nodes) is not int or max_nodes < 1):
        raise ValueError("invalid band, multiplier or search budget")
    r = model["radius"]
    queue = [(-r, r, low, high)]
    retained = []
    count = 0
    while queue and count < max_nodes:
        lo, hi, x, y = queue.pop()
        count += 1
        a, b = _range(model, lo, hi, padding_K)
        if np.any(a*x > values[..., 1]) or np.any(b*y < values[..., 0]):
            continue
        x = max(x, float(np.max(values[..., 0][b > 0]/b[b > 0], initial=0.)))
        y = min(y, float(np.min(values[..., 1][a > 0]/a[a > 0], initial=np.inf)))
        if x > y:
            continue
        mid = (lo+hi)/2
        if hi-lo <= resolution or mid in (lo, hi):
            retained.append((lo, hi, x, y))
        else:
            queue.extend([(mid, hi, x, y), (lo, mid, x, y)])
    status = "budget" if queue else "outer" if retained else "incompatible"
    return dict(status=status, boxes=retained+queue, visited=count)


def predict(*, model, boxes, padding_K=0.):
    """Hull over all retained boxes. The new protocol must share both factors."""
    if not boxes or not 0 <= padding_K < np.inf:
        raise ValueError("need a nonempty outer cover and nonnegative padding")
    lower, upper = np.inf, -np.inf
    for lo, hi, x, y in boxes:
        if not -model["radius"] <= lo <= hi <= model["radius"] or not 0 <= x <= y < np.inf:
            raise ValueError("box outside model")
        a, b = _range(model, lo, hi, padding_K)
        lower = np.minimum(lower, x*a)
        upper = np.maximum(upper, y*b)
    if not np.isfinite(upper).all():
        raise ArithmeticError("unresolved upper temperature")
    return np.stack((lower, upper), axis=-1)


def inner(*, model, boxes, bands_K, padding_K=0.):
    """Return feasible multiplier ranges at branch midpoints, subject to rounding.

    Pass bands shrunk to account for reference uncertainty. Here the
    predicted rise interval must fit inside each supplied band.
    """
    values = np.asarray(bands_K, float)
    if (values.shape != (*model["error_K"].shape, 2) or not np.isfinite(values).all()
            or np.any(values[..., 0] > values[..., 1]) or not 0 <= padding_K < np.inf):
        raise ValueError("invalid inner bands or padding")
    points = []
    for lo, hi, x, y in boxes:
        if not -model["radius"] <= lo <= hi <= model["radius"] or not 0 <= x <= y < np.inf:
            raise ValueError("box outside model")
        mid = (lo+hi)/2
        a, b = _range(model, mid, mid, padding_K)
        if np.any(a*y < values[..., 0]) or np.any(b*x > values[..., 1]):
            continue
        x = max(x, float(np.max(values[..., 0][a > 0]/a[a > 0], initial=0.)))
        y = min(y, float(np.min(values[..., 1][b > 0]/b[b > 0], initial=np.inf)))
        # Round search endpoints inward and replay the constraints.
        if x < y:
            x, y = np.nextafter(x, y), np.nextafter(y, x)
        if x <= y and np.all(a*x >= values[..., 0]) and np.all(b*y <= values[..., 1]):
            points.append((mid, float(x), float(y)))
    return points


def choose_pair(*, baseline, proposed):
    """Maximize the local two-parameter information determinant for equal noise.

    Return flat indices into proposed (gate first, receiver second).
    Do not pass validation rows. This ranking is not a confidence set.
    """
    from itertools import combinations

    def jacobian(model):
        x = model["coeff"][..., 0]
        y = model["coeff"][..., 1]-model["divided"][:, None]*x
        return np.column_stack((x.ravel(), y.ravel()))

    old = jacobian(baseline)
    new = jacobian(proposed)
    if len(new) < 2:
        raise ValueError("need two or more proposed readings")
    scores = []
    for pair in combinations(range(len(new)), 2):
        x, y = np.vstack((old, new[list(pair)])).T
        # Cauchy-Binet avoids cancellation of large diagonal products.
        value = np.sum(np.triu(np.outer(x, y)-np.outer(y, x), 1)**2)
        if not np.isfinite(value):
            raise ArithmeticError("unresolved information scale")
        scores.append((pair, float(value)))
    pair, score = max(scores, key=lambda v: v[1])
    return dict(selected=pair if score else None, scores=scores)


def restrict(*, model, boxes, bands_K, padding_K=0.):
    """Intersect an existing outer cover with extra training gates in batches."""
    bands = np.asarray(bands_K, float)
    if (bands.shape != (*model["error_K"].shape, 2) or not np.isfinite(bands).all()
            or np.any(bands[..., 0] > bands[..., 1]) or not 0 <= padding_K < np.inf):
        raise ValueError("invalid extra bands or padding")
    result = []
    for start in range(0, len(boxes), 256):
        block = np.array(boxes[start:start+256], float, copy=True)
        lo, hi, x, y = block.T
        if (not np.isfinite(block).all() or np.any(lo > hi) or np.any(x > y)
                or np.any(x < 0) or np.max(abs(block[:, :2])) > model["radius"]):
            raise ValueError("invalid boxes")
        a, b = _range(model, lo[:, None, None], hi[:, None, None], padding_K)
        possible = np.all((a*x[:, None, None] <= bands[..., 1])
                          & (b*y[:, None, None] >= bands[..., 0]), axis=(1, 2))
        left = np.divide(bands[..., 0], b, out=np.zeros_like(b), where=b > 0)
        right = np.divide(bands[..., 1], a, out=np.full_like(a, np.inf), where=a > 0)
        block[:, 2] = np.maximum(x, left.max(axis=(1, 2)))
        block[:, 3] = np.minimum(y, right.min(axis=(1, 2)))
        result.extend(block[possible & (block[:, 2] <= block[:, 3])].tolist())
    return result
