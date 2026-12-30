"""Depth moments compatible with two-quadrature field measurements."""


def depth_intervals(*, source, observed, heat, force, force_ranges, upper, error):
    """Enclose outer-half share and midpoint depth in an even, equal-bin model.

    Columns of heat are sideband fields for the entire modulated power
    in each layer at fixed DC. Force columns are signed responses per
    unknown real drive coefficient. Supply errors per Cartesian component
    as one number per complex row. All responses use the same reference.
    """
    import numpy as np

    def array(v, complex_ok=False):
        a = np.asarray(v)
        if a.dtype.kind not in ("fiuc" if complex_ok else "fiu") or not np.isfinite(a).all():
            raise ValueError("expected finite numeric arrays")
        return a.astype(complex if complex_ok else float)

    y, h, f = [array(v, True) for v in (observed, heat, force)]
    ranges, cap, eps = map(array, (force_ranges, upper, error))
    n = cap.size
    if (not isinstance(source, str) or not source.strip() or not n or n % 2
            or cap.shape != (n,) or min(cap) < 0 or max(cap) > 1 or cap.sum() < 1
            or not y.size or y.ndim != 1 or eps.shape != y.shape or min(eps) < 0
            or h.shape != (y.size, n) or f.ndim != 2 or f.shape[0] != y.size
            or ranges.shape != (f.shape[1], 2) or np.any(ranges[:, 0] > ranges[:, 1])):
        raise ValueError("check source, dimensions, even depth grid, caps and drive bounds")

    # Center the common signal using the unit-sum constraint.
    center = h.mean(axis=1)
    a = np.column_stack((h-center[:, None], f))
    b = y-center
    scale = np.maximum(np.max(abs(a), axis=1), np.maximum(abs(b), eps))
    scale[scale == 0] = 1
    a, b, eps = a/scale[:, None], b/scale, eps/scale
    A = np.vstack([a.real, -a.real, a.imag, -a.imag])
    B = np.r_[b.real+eps, -b.real+eps, b.imag+eps, -b.imag+eps]
    lo, hi = np.r_[np.zeros(n), ranges[:, 0]], np.r_[cap, ranges[:, 1]]

    return _solve(source, A, B, lo, hi, n, np.arange(n) < n//2, (np.arange(n)+.5)/n)


def _solve(source, A, B, lo, hi, n, outer, depth):
    import numpy as np
    from scipy.optimize import linprog

    unit = np.r_[np.ones(n), np.zeros(len(lo)-n)]

    def separated():
        # Seek a Farkas witness. For any feasible v, the dual bound for
        # the identically zero objective cannot be strictly positive.
        phase = linprog(np.r_[0*unit, 1.], np.column_stack((A, -np.ones(B.size))), B,
                        np.r_[unit, 0.][None], [1.], bounds=[*zip(lo, hi), (0., None)],
                        method="highs")
        if not phase.success:
            return False
        p, q = np.minimum(0., phase.ineqlin.marginals), phase.eqlin.marginals[0]
        r = -A.T @ p-q*unit
        margin = B @ p+q+np.minimum(lo*r, hi*r).sum()
        norm = 1+abs(B) @ abs(p)+abs(q)+np.maximum(abs(lo), abs(hi)) @ (abs(A).T @ abs(p)+abs(q)*unit)
        return np.isfinite(margin) and margin > 1e-9*norm

    def endpoint(c):
        fit = linprog(c, A, B, unit[None], [1.], bounds=np.column_stack((lo, hi)),
                      method="highs", options=dict(primal_feasibility_tolerance=1e-10,
                                                   dual_feasibility_tolerance=1e-10))
        if not fit.success:
            return None
        v = fit.x
        violation = max(abs(unit @ v-1), max(A @ v-B), max(lo-v), max(v-hi))
        # Weak duality with explicit box minimization of the stationarity defect.
        p, q = np.minimum(0., fit.ineqlin.marginals), fit.eqlin.marginals[0]
        residual = c-A.T @ p-q*unit
        bound = B @ p+q+np.minimum(lo*residual, hi*residual).sum()
        if (not np.isfinite([bound, *v]).all() or violation > 1e-8
                or abs(c @ v-bound) > 1e-7):
            return None
        return dict(lower=float(bound), fractions=v[:n].tolist(), drives=v[n:].tolist())

    result = dict(source=source, status="bounded")
    for name, weights in (("outer_half", outer), ("depth", depth)):
        c = np.r_[weights, np.zeros(len(lo)-n)]
        low, high = endpoint(c), endpoint(-c)
        if low is None or high is None:
            return dict(source=source, status="incompatible" if separated() else "unresolved")
        interval = [low.pop("lower"), -high.pop("lower")]
        if interval[0] > interval[1]+1e-9:
            return dict(source=source, status="unresolved")
        result[name] = dict(interval=sorted(interval), witnesses=[low, high])
    return result


def depth_models(*, source, observed, heat, force, force_ranges, upper, error):
    """Compare a finite set and the common first-to-last interpolation.

    heat and force have a leading model dimension. Results marked
    independent and shared are outer relaxations of the interpolation
    union. Their witnesses solve the relaxations only. The intersection
    uses a single profile and drive vector for every interpolation.
    """
    import numpy as np

    h, f = np.asarray(heat), np.asarray(force)
    if h.ndim != 3 or f.ndim != 3 or len(h) != len(f) or len(h) < 2:
        raise ValueError("supply two or more matched field models")

    def fit(a, b, obs=observed, eps=error, ranges=force_ranges):
        return depth_intervals(source=source, observed=obs, heat=a, force=b,
                               force_ranges=ranges, upper=upper, error=eps)

    rows = [fit(a, b) for a, b in zip(h, f)]
    bounded = [r for r in rows if r["status"] == "bounded"]
    if any(r["status"] == "unresolved" for r in rows):
        finite = dict(status="unresolved")
    elif not bounded:
        finite = dict(status="incompatible")
    else:
        finite = dict(status="bounded")
        for key in ("outer_half", "depth"):
            ends = [r[key]["interval"] for r in bounded]
            finite[key] = dict(interval=[min(x for x, y in ends), max(y for x, y in ends)])

    h, f = h.astype(complex), f.astype(complex)
    both = fit(np.vstack((h[0], h[-1])), np.vstack((f[0], f[-1])),
               np.tile(observed, 2), np.tile(error, 2))
    mid, drive = (h[0]+h[-1])/2, (f[0]+f[-1])/2
    dh, df = (h[-1]-h[0])/2, (f[-1]-f[0])/2
    lo, hi = np.asarray(force_ranges, float).T

    def minimum(a, b):
        # Capped simplex minimum via fractional knapsack, then force box.
        order = np.argsort(a, axis=1)
        cap = np.asarray(upper, float)[order]
        mass = np.minimum(cap, np.maximum(0., 1.-(cap.cumsum(axis=1)-cap)))
        return ((mass*np.take_along_axis(a, order, axis=1)).sum(axis=1)
                +np.minimum(b*lo, b*hi).sum(axis=1))

    a = np.stack([dh.real, dh.imag])
    b = np.stack([df.real, df.imag])
    bounds = [(minimum(u, v), -minimum(-u, -v)) for u, v in zip(a, b)]
    lower, upper_delta = np.array(bounds).transpose(1, 0, 2)
    center = (lower+upper_delta)/2
    radius = (upper_delta-lower)/2
    # One real t in [-1,1] multiplies the whole centered field shift.
    # Only t times the remaining deviations is relaxed independently.
    common = center[0]+1j*center[1]
    independent = fit(mid, drive, eps=error+(abs(center)+radius).max(axis=0))
    shared = fit(mid, np.column_stack((drive, common)), eps=error+radius.max(axis=0),
                 ranges=[*force_ranges, [-1., 1.]])
    return dict(source=source, models=rows, finite_hull=finite, intersection=both,
                independent=independent, shared=shared)
