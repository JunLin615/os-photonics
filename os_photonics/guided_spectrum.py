"""Cross-frequency thermal impedance constraints for a collocated scalar port."""
from .film_loads import _finite


def thermal_spectrum(*, source, dc_K_W, observed_Hz, observed_K_W, error_K_W,
                     target_Hz, scale_Hz, segments):
    """Test compatibility and bound held-out complex thermal impedances.

    The nonnegative distribution of positive relaxation times has
    prescribed total DC resistance. Component errors are independent.
    An outer-only fit never establishes feasibility.
    """
    import numpy as np
    from scipy.optimize import linprog

    f, z, e, target = map(np.asarray, (observed_Hz, observed_K_W, error_K_W, target_Hz))
    if (not isinstance(source, str) or not source.strip()
            or not all(_finite(v) and v > 0 for v in (dc_K_W, scale_Hz))
            or type(segments) is not int or segments < 2 or f.shape != z.shape or f.shape != e.shape
            or z.dtype.kind not in "fiuc" or not np.isfinite(z).all()
            or any(v.ndim != 1 or v.size == 0 or v.dtype.kind not in "fiu" or not np.isfinite(v).all()
                   for v in (f, target, e)) or min(f) <= 0 or min(target) <= 0 or min(e) < 0):
        raise ValueError("supply positive frequencies, DC resistance and finite port observations")
    x = np.linspace(0., 1., segments+1)

    def basis(freq):
        r = freq[:, None]/scale_Hz
        values = (1-x)/(1-x+1j*r*x)
        # Minimize squared denominator on each segment and use |H''|
        # times step squared / 8 as a linear interpolation allowance.
        s = np.clip(1/(1+r*r), x[:-1], x[1:])
        den = np.hypot(1-s, r*s)
        margin = r*np.hypot(1., r)/(4*segments**2*den**3)
        padding = np.zeros((len(freq), 1))
        radii = np.maximum(np.hstack((padding, margin)), np.hstack((margin, padding)))
        if not np.isfinite(values).all() or not np.isfinite(radii).all():
            raise ValueError("unresolved frequency scaling")
        return values, radii

    h, margin = basis(f)
    y, eps = z/dc_K_W, e/dc_K_W
    exact = np.vstack((h.real, -h.real, h.imag, -h.imag))
    outer = exact-np.tile(margin, (4, 1))
    center = np.r_[y.real, -y.real, y.imag, -y.imag]
    rhs = center+np.tile(eps, 4)
    unit = np.ones(len(x))
    info = dict(source=source, status="unresolved")
    phase = linprog(np.r_[0*unit, 1.], np.column_stack((outer, -np.ones(len(rhs)))), rhs,
                    np.r_[unit, 0.][None], [1.], method="highs")
    if not phase.success:
        return info
    p = np.minimum(0., phase.ineqlin.marginals)
    gap = rhs @ p+np.min(-outer.T @ p)
    if gap > 1e-10*(1+abs(rhs) @ abs(p)+np.max(abs(outer).T @ abs(p))):
        return dict(info, status="incompatible", separating_weights=p.tolist(), margin=float(gap))

    def bound(c):
        fit = linprog(c, outer, rhs, unit[None], [1.], method="highs")
        if not fit.success:
            return None
        p = np.minimum(0., fit.ineqlin.marginals)
        # Minimize the dual residual exactly on the unit simplex.
        value = rhs @ p+np.min(c-outer.T @ p)
        return float(dc_K_W*value) if np.isfinite(value) else None

    rows = []
    data, radius = basis(target)
    for freq, row, uncertainty in zip(target, data, radius):
        entry = dict(frequency_Hz=float(freq))
        for key, values in (("real_K_W", row.real), ("imag_K_W", row.imag)):
            lo, neg = bound(values-uncertainty), bound(-values-uncertainty)
            if lo is None or neg is None or lo > -neg+1e-9*dc_K_W:
                return info
            entry[key] = sorted([lo, -neg])
        rows.append(entry)
    info.update(targets=rows, status="outer")
    # Keep both compactification endpoints out of the finite witness.
    fit = linprog(np.zeros(segments-1), exact[:, 1:-1], center+.9999*np.tile(eps, 4),
                  unit[None, 1:-1], [1.], method="highs")
    if fit.success:
        mask = fit.x > 0
        s = x[1:-1][mask]
        if not len(s):
            return info
        tau = s/((1-s)*2*np.pi*scale_Hz)
        weights = dc_K_W*fit.x[mask]/fit.x[mask].sum()
        def evaluate(freq):
            return (1/(1+2j*np.pi*freq[:, None]*tau)) @ weights
        defect = evaluate(f)-z
        if np.all(np.maximum(abs(defect.real), abs(defect.imag)) <= e):
            info.update(status="witnessed", time_s=tau.tolist(), resistance_K_W=weights.tolist())
            for entry, value in zip(rows, evaluate(target)):
                entry["witness_K_W"] = [float(value.real), float(value.imag)]
    return info
