"""Conservative projection of optical quadrature power onto thermal centres."""
from itertools import product
import numpy as np


def deposit(*, points_m, power_W, origin_m, spacing_m, shape):
    """Grid-centre trilinear weights, x fastest. Reject uncovered samples."""
    p, w = np.asarray(points_m, float), np.asarray(power_W, float)
    origin, step, size = np.asarray(origin_m, float), np.asarray(spacing_m, float), np.asarray(shape)
    if (w.ndim != 1 or not len(w) or p.shape != (len(w), 3)
            or not np.all(w >= 0) or not np.isfinite(w.sum()) or not np.isfinite(p).all()
            or origin.shape != (3,) or step.shape != (3,) or size.shape != (3,)
            or not np.isfinite(origin).all() or not np.isfinite(step).all()
            or not np.all(step > 0) or size.dtype.kind not in "iu" or np.any(size < 2)):
        raise ValueError("expected weighted points and a finite three-dimensional grid")
    size = tuple(map(int, size))
    volume = np.prod(step)
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError("unresolved grid cell volume")
    u = (p-origin)/step-.5
    high = np.array(size)-1
    if np.any((u < 0) | (u > high)):
        raise ValueError("points outside convex hull of grid centres")
    lo = np.minimum(np.floor(u).astype(int), high-1)
    fraction = u-lo
    cells = np.zeros(size, float, order="F")
    for bits in product((0, 1), repeat=3):
        weight = np.prod(np.where(bits, fraction, 1-fraction), axis=1)
        np.add.at(cells, tuple((lo+bits).T), w*weight)
    density = cells.ravel(order="F")/volume
    if not np.isfinite(density).all():
        raise ArithmeticError("unresolved thermal density")
    return dict(shape=list(size), origin_m=origin.tolist(), spacing_m=step.tolist(),
                generation_W_m3=density.tolist())


def point_heat(solution, *, source, center_m=(0, 0, 0), axes_bench=np.eye(3)):
    """Map an optical sample rule to SI. Rows are optical axes in bench coordinates."""
    axes, center = np.asarray(axes_bench, float), np.asarray(center_m, float)
    if (not isinstance(source, str) or not source.strip() or "samples" not in solution
            or axes.shape != (3, 3) or center.shape != (3,) or not np.isfinite(center).all()
            or not np.isfinite(axes).all() or np.linalg.det(axes) <= 0
            or not np.allclose(axes@axes.T, np.eye(3), rtol=0, atol=1e-12)):
        raise ValueError("expected source, samples and right-handed bench frame")
    s = solution["samples"]
    points = center+np.asarray(s["points_nm"])*1e-9@axes
    volume = np.asarray(s["weights_nm3"])*1e-27
    density = np.asarray(s["density_W_nm3"])*1e27
    if (volume.ndim != 1 or not volume.size or points.shape != (volume.size, 3)
            or density.shape != volume.shape or not np.all(volume > 0)
            or not np.all(density >= 0) or not np.isfinite(points).all()
            or not np.isfinite(volume).all()):
        raise ValueError("invalid volume quadrature")
    power = volume*density
    total = power.sum()
    if not np.isfinite(total):
        raise ArithmeticError("nonfinite power")
    centroid = (power/total)@points if total else None
    return dict(frame="bench", source=source, points_m=points, weights_m3=volume,
                density_W_m3=density, power_W=power, total_W=float(total), centroid_m=centroid)
