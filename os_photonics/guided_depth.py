"""Depth moments compatible with two-quadrature field measurements."""


def depth_intervals(*, source, observed, heat, force, force_ranges, upper, error):
    """Enclose outer-half share and midpoint depth in an even, equal-bin model.

    Columns of heat are sideband fields for the entire modulated power
    in each layer at fixed DC. Force columns are signed responses per
    unknown real drive coefficient. Supply errors per Cartesian component
    as one number per complex row. All responses use the same reference.
    """
    import numpy as np
    from scipy.optimize import linprog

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
    unit = np.r_[np.ones(n), np.zeros(f.shape[1])]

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
    for name, weights in (("outer_half", np.arange(n) < n//2), ("depth", (np.arange(n)+.5)/n)):
        c = np.r_[weights, np.zeros(f.shape[1])]
        low, high = endpoint(c), endpoint(-c)
        if low is None or high is None:
            return dict(source=source, status="unresolved")
        interval = [low.pop("lower"), -high.pop("lower")]
        if interval[0] > interval[1]+1e-9:
            return dict(source=source, status="unresolved")
        result[name] = dict(interval=sorted(interval), witnesses=[low, high])
    return result
