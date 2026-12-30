"""Positive surface distributions with prescribed linear nodal actions."""
from .film_loads import _finite, _vector


def positive_trace(*, size_m, xy_m, triangles, nodal, fraction=1.):
    """Return one uniform subtriangle per fully active face of a conforming mesh.

    The user supplies nonoverlapping faces and nonnegative nodal integrals.
    The returned cell totals have exactly the same units as the inputs.
    """
    import numpy as np

    xy, faces, b = map(np.asarray, (xy_m, triangles, nodal))
    if (not _vector(size_m, 2) or min(size_m) <= 0 or not _finite(fraction) or not 0 < fraction <= 1
            or xy.ndim != 2 or xy.shape[1] != 2 or xy.dtype.kind not in "fiu"
            or not np.isfinite(xy).all() or np.any(xy < 0) or np.any(xy > size_m)
            or faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
            or not faces.size or faces.min() < 0 or faces.max() >= len(xy)
            or b.shape != (len(xy),) or b.dtype.kind not in "fiu" or not np.isfinite(b).all()
            or min(b) < 0 or max(b) == 0):
        raise ValueError("supply a planar mesh, nonzero nonnegative loads and fraction in (0,1]")
    ids = np.flatnonzero((b[faces] > 0).all(axis=1))
    selected = faces[ids].astype(int)
    vertices = xy.astype(float)[selected]
    area = abs(np.linalg.det(vertices[:, 1:]-vertices[:, :1]))/2
    share = np.bincount(selected.ravel(), weights=np.repeat(area, 3), minlength=len(xy))
    if np.any((b > 0) & (share == 0)) or np.any(area <= 0):
        raise ValueError("every active node must belong to a fully active triangle of positive area")
    local = b[selected]*(area[:, None]/share[selected])
    total = local.sum(axis=1)
    bary = local/total[:, None]
    scale = 3*fraction*bary.min(axis=1)
    # Each subtriangle vertex has barycentric coordinates
    # bary + scale*(e_i - 1/3); their mean is exactly bary.
    transform = bary[:, None, :]+scale[:, None, None]*(np.eye(3)-1/3)
    cells = transform @ vertices
    actual = abs(np.linalg.det(cells[:, 1:]-cells[:, :1]))/2
    if np.any(actual <= 0) or not np.allclose(actual, area*scale**2, rtol=1e-8, atol=0):
        raise ValueError("unresolved subtriangle area")
    density = total/actual
    if not np.isfinite(density).all():
        raise ValueError("nonfinite reconstructed density")
    return dict(face_indices=ids, cells_m=cells, total=total, density=density)


def positive_moments(*, size_m, cells_m, total, orders):
    """Raw cosine moments of uniform triangular patches in the same frame."""
    import numpy as np

    cells, power = np.asarray(cells_m), np.asarray(total)
    if (not _vector(size_m, 2) or min(size_m) <= 0 or not _vector(orders, 2)
            or any(type(i) is not int or i < 0 for i in orders) or cells.ndim != 3
            or cells.shape[1:] != (3, 2) or cells.dtype.kind not in "fiu" or not cells.size
            or not np.isfinite(cells).all() or power.shape != (len(cells),)
            or power.dtype.kind not in "fiu" or not np.isfinite(power).all() or min(power) < 0
            or np.any(cells < -1e-14*np.array(size_m)) or np.any(cells > (1+1e-14)*np.array(size_m))):
        raise ValueError("supply finite triangle coordinates and nonnegative totals")
    cells = cells.astype(float)
    if np.any(np.linalg.det(cells[:, 1:]-cells[:, :1]) == 0):
        raise ValueError("degenerate triangle")
    kx = np.arange(orders[0]+1)[:, None]*np.pi/size_m[0]
    ky = np.arange(-orders[1], orders[1]+1)[None]*np.pi/size_m[1]
    values = np.zeros((kx.size, ky.size))
    for tri, amount in zip(cells, power):
        # Integrate first along the edge of largest projected phase span.
        a, b, c = np.sort(np.array([kx*x+ky*y for x, y in tri]), axis=0)
        def edge(x):
            return np.sin((x+b)/2)*np.sinc((x-b)/(2*np.pi))
        span = c-a
        mean = (a+b+c)/3
        variance = ((a-mean)**2+(b-mean)**2+(c-mean)**2)/12
        limit = np.cos(mean)*(1-variance/2)
        values += amount*np.divide(2*(edge(c)-edge(a)), span, out=limit, where=span >= 1e-4)
    n = orders[1]
    return (values[:, n:]+values[:, n::-1])/2
