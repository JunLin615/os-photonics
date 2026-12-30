"""Signed thermal observations of point sources in a constant-conductivity box."""
import numpy as np


def project(*, points_m, power_W, origin_m, lengths_m, conductivity_W_mK, modes, shape=None, widths_m=None):
    """Volume mean temperature rise times mixed cosine/sine test functions.

    Prescribe zero rise at z-min and zero flux on the other five faces.
    Optional widths_m gives the full side lengths of uniform source boxes
    about the points, one triple or one per point. Zero means a delta.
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
    if widths_m is not None:
        width = np.asarray(widths_m, float)
        if (shape is not None or width.shape not in ((3,), p.shape)
                or not np.isfinite(width).all() or np.any(width < 0)):
            raise ValueError("use nonnegative finite source widths in continuum only")
        # A center constructed as origin + (i+.5)*step may miss a face by ulps.
        if np.any(width/2 > np.minimum(x, length-x)+8*np.spacing(length)):
            raise ValueError("uncovered source box")
        basis *= np.sinc(width[..., None, :]*wave/(2*np.pi)).prod(axis=-1)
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


def _matrix(points, power, box):
    basis = project(points_m=points, power_W=power, **box)["basis"]
    xyz = (np.asarray(points)-box["origin_m"])/box["lengths_m"]
    return np.column_stack((np.ones(len(points)), xyz, basis)).T


def match(*, points_m, power_W, centers_m, deposited_W, widths_m=None, **box):
    """Minimize fractional L1 redistribution on the positive support (SciPy).

    Target points are deltas. widths_m applies only to receiving centers.
    Preserve power, centroid and the requested source moments. HiGHS
    status 2 is numerical evidence only. No fallback power on failure.
    """
    from scipy.optimize import linprog

    original = _matrix(points_m, power_W, box)
    grid = _matrix(centers_m, deposited_W, dict(box, widths_m=widths_m))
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


def envelope(*, points_m, power_W, centers_m, deposited_W, observations, l1_limit=None,
             bands=None, widths_m=None, **box):
    """Optimize linear observations over the training constraints of match.

    Each row of observations acts on power fractions. Optional bands are
    [lower, upper] pairs in the same units, tested jointly after ranging.
    Returns full endpoint power vectors. A solver failure is never a bound.
    """
    from scipy.optimize import linprog
    from scipy.sparse import eye, hstack, vstack, csr_matrix

    total = np.sum(power_W, dtype=float)
    grid = _matrix(centers_m, deposited_W, dict(box, widths_m=widths_m))
    source = _matrix(points_m, power_W, box)
    p = np.asarray(deposited_W, float)
    c = np.asarray(observations, float)
    if (not 0 < total < np.inf or not np.isclose(p.sum(), total, atol=0, rtol=1e-10)
            or c.ndim != 2 or c.shape[1] != len(p) or not len(c) or not np.isfinite(c).all()
            or (l1_limit is not None and not 0 <= l1_limit < np.inf)):
        raise ValueError("invalid totals, observations or redistribution limit")
    active = p > 0
    base = p[active]/total
    a = grid[:, active]
    target = source@(np.asarray(power_W)/total)
    n = len(base)
    costs = c[:, active]
    eq = csr_matrix(a)
    upper = rhs = None
    if l1_limit is not None:
        # Auxiliary variables majorize the absolute displacement.
        identity = eye(n)
        upper = vstack([hstack([identity, -identity]), hstack([-identity, -identity]),
                        csr_matrix(np.r_[np.zeros(n), np.ones(n)])])
        rhs = np.r_[base, -base, l1_limit]
        eq = hstack([eq, csr_matrix(eq.shape)])
        costs = np.hstack([costs, np.zeros_like(costs)])
    scale = np.max(abs(costs), axis=1)
    scale[scale == 0] = 1
    costs = costs/scale[:, None]
    if bands is not None:
        bands = np.asarray(bands, float)
        if (bands.shape != (len(costs), 2) or not np.isfinite(bands).all()
                or np.any(bands[:, 0] > bands[:, 1])):
            raise ValueError("invalid joint bands")

    def run(cost, joint=False, inset=0.):
        ub, b = upper, rhs
        if joint:
            extra = csr_matrix(np.vstack([costs, -costs]))
            bounds = np.r_[bands[:, 1]/scale, -bands[:, 0]/scale] - inset
            ub = extra if ub is None else vstack([ub, extra])
            b = bounds if b is None else np.r_[b, bounds]
        fit = linprog(cost, A_eq=eq, b_eq=target, A_ub=ub, b_ub=b, method="highs",
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        if not fit.success:
            return dict(status="infeasible_numeric" if fit.status == 2 else "unresolved")
        x = np.maximum(fit.x[:n], 0)
        residual = np.max(abs(a@x-target))
        distance = np.sum(abs(x-base))
        fractions = np.zeros_like(p)
        fractions[active] = x
        values = c@fractions
        if (not np.isfinite(values).all() or not residual <= 1e-9
                or (l1_limit is not None and distance > l1_limit+1e-9)
                or (joint and (np.any(values < bands[:, 0]) or np.any(values > bands[:, 1])))):
            return dict(status="unresolved")
        return dict(status="witness", power_W=total*fractions, values=values,
                    relative_l1=distance, residual=residual)

    result = dict(endpoints=[[run(row), run(-row)] for row in costs])
    if bands is not None:
        zero = np.zeros(costs.shape[1])
        result["joint"] = run(zero, True)
        # A basic solution on a band edge can round outside. Search just
        # inside for a witness, never infer exclusion from the inset LP.
        if result["joint"]["status"] == "unresolved":
            retry = run(zero, True, 5e-10)
            if retry["status"] == "witness":
                result["joint"] = retry
    return result


def inscribe(*, centers_m, deposited_W, center_m, radius_m, side_m):
    """Keep strictly interior centers and shrink their cubes inside a sphere.

    Preserve the total by proportionally redistributing omitted watts.
    This reference distribution need not retain the original centroid.
    """
    c, p, origin = [np.asarray(a, float) for a in (centers_m, deposited_W, center_m)]
    if (p.ndim != 1 or c.shape != (len(p), 3) or origin.shape != (3,)
            or not all(np.isfinite(a).all() for a in (c, p, origin))
            or not 0 < radius_m < np.inf or not 0 < side_m < np.inf
            or np.any(p < 0) or not np.isfinite(p.sum())):
        raise ValueError("invalid sphere or cells")
    d = np.abs(c-origin)/radius_m
    gap = 1.-np.sum(d*d, axis=1)
    kept = (gap > 0) & (p > 0)
    if not np.any(kept):
        raise ValueError("no positive interior support")
    d, gap = d[kept], gap[kept]
    # Positive root of 3h² + 2 sum(d) h = 1 - d·d in radius units.
    s = d.sum(axis=1)
    h = gap/(s+np.sqrt(s*s+3*gap))
    width = np.minimum(side_m, 2*(1-32*np.finfo(float).eps)*h*radius_m)
    if np.any(width <= 0) or np.any(np.sum((d+width[:, None]/radius_m/2)**2, axis=1) > 1):
        raise ArithmeticError("unresolved inscribed width")
    return dict(centers_m=c[kept], deposited_W=p[kept]/p[kept].sum()*p.sum(),
                widths_m=np.repeat(width[:, None], 3, axis=1), indices=np.flatnonzero(kept),
                omitted_W=p[~kept].sum())
