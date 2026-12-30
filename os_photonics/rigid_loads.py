"""Equivalent point forces preserving virtual work on a rigid support."""
import numpy as np


def distribute(*, source, force_N, torque_Nm, center_m, points_m, axes_bench=np.eye(3)):
    """Return the minimum-norm point forces and diagnostics.

    Input torque is about center_m. Rows of axes_bench are the directions
    of the input frame axes in bench coordinates. All points are already in
    the bench frame. This reduction does not preserve elastic work.
    """
    f, t = np.asarray(force_N, float), np.asarray(torque_Nm, float)
    center, points = np.asarray(center_m, float), np.asarray(points_m, float)
    axes = np.asarray(axes_bench, float)
    if (not isinstance(source, str) or not source.strip() or f.shape != (3,)
            or t.shape != (3,) or center.shape != (3,) or axes.shape != (3, 3)
            or points.ndim != 2 or points.shape[1] != 3 or len(points) < 3
            or not all(np.isfinite(v).all() for v in (f, t, center, points, axes))
            or np.linalg.det(axes) <= 0 or not np.allclose(axes@axes.T, np.eye(3),
                                                         rtol=0, atol=1e-12)):
        raise ValueError("expected finite rigid loads, bench points and right-handed frame")
    f, t = f@axes, t@axes
    r = points-center
    mean = r.mean(axis=0)
    arms = r-mean
    length = np.sqrt(np.mean(np.sum(arms**2, axis=1)))
    if not np.isfinite(length) or length <= 0:
        raise ValueError("zero or unresolved support span")
    # Work conjugate to translations and rotations at the point centroid.
    translate = np.tile(np.eye(3), (len(points), 1, 1))
    rotate = np.cross(np.eye(3)[None, :, :], arms[:, None, :]/length)
    matrix = np.concatenate([translate, rotate], axis=1).transpose(1, 0, 2).reshape(6, -1)
    rhs = np.r_[f, (t-np.cross(mean, f))/length]
    loads, _, rank, s = np.linalg.lstsq(matrix, rhs, rcond=None)
    if rank < 6 or not np.isfinite(loads).all():
        raise ValueError("support does not resolve all rigid motions")
    loads = loads.reshape(-1, 3)
    return dict(transfer=dict(frame="bench", source=source, points_m=points.tolist(),
                              forces_N=loads.tolist()),
                condition=float(s[0]/s[-1]), span_m=float(length),
                force_error_N=loads.sum(axis=0)-f,
                torque_error_Nm=np.cross(r, loads).sum(axis=0)-t)


def audit(*, result, nodes_m, center_m, expected_force_N, expected_torque_Nm, count):
    """Check a Physics force transfer, with expected vectors in bench axes."""
    if (type(count) is not int or count < 1 or result["covered_indices"] != list(range(count))
            or result["multiple_indices"] or result["uncovered_indices"]
            or result["unmapped_norm_sum_N"] != 0):
        raise ValueError("incomplete or ambiguous point transfer")
    p, loads = np.asarray(nodes_m, float), np.asarray(result["loads_N"], float)
    c, f, t = (np.asarray(v, float) for v in (center_m, expected_force_N, expected_torque_Nm))
    if (p.ndim != 2 or not len(p) or p.shape[1] != 3 or loads.shape != p.shape
            or any(v.shape != (3,) for v in (c, f, t))
            or not all(np.isfinite(v).all() for v in (p, loads, c, f, t))):
        raise ValueError("expected finite bench coordinates and nodal loads")
    # Evaluate work directly for six independent infinitesimal motions.
    translation = np.array([np.sum(loads@u) for u in np.eye(3)])
    rotation = np.array([np.sum(np.cross(u, p-c)*loads) for u in np.eye(3)])
    origin = np.cross(p, loads).sum(axis=0)
    return dict(force_error_N=translation-f, torque_error_Nm=rotation-t,
                origin_error_Nm=origin-(t+np.cross(c, f)))
