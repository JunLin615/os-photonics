"""Signed thermal observations of point sources in a constant-conductivity box."""
import numpy as np


def project(*, points_m, power_W, origin_m, lengths_m, conductivity_W_mK, modes, shape=None):
    """Volume mean temperature rise times mixed cosine/sine test functions.

    Prescribe zero rise at z-min and zero flux on the other five faces.
    With shape, use the cell-centered finite-volume operator and centers.
    """
    p, power = np.asarray(points_m, float), np.asarray(power_W, float)
    origin, length = np.asarray(origin_m, float), np.asarray(lengths_m, float)
    indices = np.asarray(modes)
    if (p.shape != (power.size, 3) or power.ndim != 1 or not power.size
            or length.shape != (3,) or origin.shape != (3,) or indices.ndim != 2
            or indices.shape[1] != 3 or not len(indices) or indices.dtype.kind not in "iu"
            or not np.all(indices >= 0) or not np.all(length > 0) or np.any(power < 0)
            or not all(np.isfinite(v).all() for v in (p, power, origin, length))
            or not 0 < conductivity_W_mK < np.inf):
        raise ValueError("invalid source, thermal box or mode indices")
    x = p-origin
    if not np.all((x >= 0) & (x <= length)):
        raise ValueError("uncovered point source")
    wave = np.pi*(indices+[0, 0, .5])/length
    argument = x[:, None, :]*wave
    basis = np.cos(argument[:, :, :2]).prod(axis=2)*np.sin(argument[:, :, 2])
    if shape is not None:
        size = np.asarray(shape)
        if (size.shape != (3,) or size.dtype.kind not in "iu" or not np.all(size >= 2)
                or np.any(indices >= size)):
            raise ValueError("use resolved cell-centered modes")
        step = length/size
        cell = x/step-.5
        if not np.allclose(cell, np.rint(cell), rtol=0, atol=1e-9):
            raise ValueError("finite-volume powers must be at cell centers")
        wave = 2*np.sin(wave*step/2)/step
    eigenvalues = (wave**2).sum(axis=1)
    moments = power@basis
    temperatures = moments/(conductivity_W_mK*length.prod()*eigenvalues)
    if not (np.isfinite(temperatures).all() and np.isfinite(eigenvalues).all()):
        raise ArithmeticError("unresolved thermal modes")
    return dict(projection_K=temperatures, source_W=moments, eigenvalue_m2_inv=eigenvalues,
                basis=basis)


def match(*, points_m, power_W, centers_m, deposited_W, **box):
    """Minimize fractional L1 redistribution on the positive support (SciPy).

    Preserve power, centroid and the requested source moments. HiGHS
    status 2 is numerical evidence only. No fallback power on failure.
    """
    from scipy.optimize import linprog

    def matrix(points, power):
        basis = project(points_m=points, power_W=power, **box)["basis"]
        xyz = (np.asarray(points)-box["origin_m"])/box["lengths_m"]
        return np.column_stack((np.ones(len(points)), xyz, basis)).T

    original = matrix(points_m, power_W)
    grid = matrix(centers_m, deposited_W)
    total = np.sum(power_W, dtype=float)
    p = np.asarray(deposited_W, float)
    if not 0 < total < np.inf or not np.isclose(p.sum(), total, atol=0, rtol=1e-10):
        raise ValueError("expected matching positive totals")
    active = p > 0
    base = p[active]/total
    a = grid[:, active]
    target = original@(np.asarray(power_W)/total)
    fit = linprog(np.ones(2*len(base)), A_eq=np.hstack((a, -a)), b_eq=target-a@base,
                  bounds=[(0, None)]*len(base)+[(0, b) for b in base],
                  method="highs", options={"primal_feasibility_tolerance": 1e-10,
                                          "dual_feasibility_tolerance": 1e-10})
    if not fit.success:
        return dict(status="infeasible_numeric" if fit.status == 2 else "unresolved")
    plus, minus = np.split(fit.x, 2)
    result = np.zeros_like(p)
    result[active] = total*np.maximum(0, base+plus-minus)
    residual = np.max(np.abs(grid@(result/total)-target))
    if not residual <= 1e-9:
        return dict(status="unresolved")
    return dict(status="matched", power_W=result, residual=residual,
                relative_l1=np.abs(result-p).sum()/total)
