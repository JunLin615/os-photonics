"""Real coherent weights for paired axial winding increments in vacuum."""
import numpy as np
from .cylindrical_recoil import amplitudes


def forms(*, sources, wavelength_nm, irradiance_W_m2, direction, winding, nodes, cutoff):
    """Return four phase quadratures of real quadratic forms on source weights.

    Every source is a triple of arrays (sites_nm, forward_nm3, reverse_nm3)
    in a common Cartesian frame, shape (sites, 3). Supply complex dipole
    differences for each arm, already background-subtracted, per unit field.
    The convention and hypotheses of winding_increment(paired=True) apply.
    Axes are phase, observable (axial N, axial N m, net W, sidebands W),
    source and source. Only noncentral increments are included.
    """
    if (type(winding) is not int or abs(winding) < 3 or type(cutoff) is not int
            or cutoff <= abs(winding) or not 0 < irradiance_W_m2 < np.inf):
        raise ValueError("require positive irradiance and 3 <= |winding| < cutoff")
    arms = []
    for points, forward, reverse in sources:
        if np.iscomplexobj(points):
            raise ValueError("expected real locations")
        r = np.asarray(points, float)
        p = np.asarray([forward, reverse], complex)
        if (r.ndim != 2 or r.shape[1] != 3 or not len(r) or p.shape != (2,)+r.shape
                or not np.isfinite(p).all()):
            raise ValueError("expected two dipole arrays matching nonempty sites")
        pair = []
        for arm in p:
            data = [dict(center_nm=site, moment_nm3=np.column_stack((a.real, a.imag)))
                    for site, a in zip(r, arm)]
            m, mu, weights, field = amplitudes(moments=data, wavelength_nm=wavelength_nm,
                                              direction=direction, nodes=nodes, cutoff=cutoff)
            # Signed multiples of winding plus either incident spin.
            keep = ((abs(m) != 1) & (((m-1) % winding == 0) | ((m+1) % winding == 0)))
            pair.append(field[:, keep])
        arms.append(pair)
    if not arms:
        raise ValueError("need at least one source")
    forward, reverse = np.moveaxis(np.array(arms), 1, 0)
    light = 299792458
    omega = 2*np.pi*light*1e9/wavelength_nm
    measure = weights[:, None, None]*irradiance_W_m2*1e-18
    result = []
    for phase in (1, 1j, -1, -1j):
        field = forward+phase*reverse

        def gram(factor):
            weighted = (field*measure*factor).reshape(len(arms), -1)
            matrix = (weighted@field.reshape(len(arms), -1).conj().T).real
            return .5*(matrix+matrix.T)

        power = gram(1.)
        result.append([gram(-mu[:, None, None]/light),
                       gram(-m[keep][None, :, None]/omega), -power, power])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite radiation forms")
    return np.array(result)


def _minimum_rule(cost, spread):
    """Linear minimizer for two axes with equal, even roll counts."""
    if spread is None:
        w = np.zeros_like(cost)
        w[np.argmin(cost)] = 1.
        return w
    groups = cost.reshape(2, -1)
    n = groups.shape[1]
    w = np.full_like(groups, (1-spread)/n)
    np.put_along_axis(w, groups.argsort(axis=1)[:, :n//2], (1+spread)/n, axis=1)
    w[np.argmax((w*groups).sum(axis=1))] = 0.
    return w.ravel()


def roll_floor(power, center_rad, half_width_rad, *, spread, pieces, iterations):
    """Bracket minimum sideband W over phase and nonnegative unit-sum weights.

    Use forms(...)[:, 3] with equal even roll counts on two successive axes.
    Either axis total may range from zero to one. Within each axis, bound
    deviations from mean roll weight by spread times that mean (0 to 1).
    None allows the whole simplex. Requires genuine positive semidefinite
    power forms for every phase. No rounding allowance is included.
    """
    from .green_jones import phase_bounds
    q = np.asarray(power, float)
    if (q.ndim != 3 or q.shape[0] != 4 or q.shape[1] != q.shape[2] or not q.size
            or q.shape[1] % 4 or not np.isfinite(q).all()
            or not np.array_equal(q, q.swapaxes(-1, -2))
            or type(iterations) is not int or iterations < 0
            or type(pieces) is not int or pieces < 1
            or not np.isfinite(center_rad) or not 0 <= half_width_rad < np.inf
            or (spread is not None and not 0 <= spread <= 1)):
        raise ValueError("expected four symmetric power forms, phase arc and valid roll settings")
    width = half_width_rad/pieces
    best, floor = np.inf, np.inf
    for j in range(pieces):
        center = center_rad+(2*j+1-pieces)*width
        matrix = phase_bounds(q, center, 0.)[0]
        w = np.full(len(matrix), 1/len(matrix))
        for _ in range(iterations):
            slope = matrix@w
            d = _minimum_rule(slope, spread)-w
            decrease = -d@slope
            if decrease <= 0:
                break
            curvature = d@matrix@d
            w = w+d*(decrease/curvature if curvature > decrease else 1.)
        # At every phase and every feasible v, P(v) >= 2 v'Qw - w'Qw.
        # Use sum(v)=1 to distribute the constant before minimizing on the arc.
        field = q@w
        power_at_w = field@w
        cost = phase_bounds(2*field-power_at_w[:, None], center, width)[0]
        floor = min(floor, float(cost@_minimum_rule(cost, spread)))
        value = float(phase_bounds(power_at_w, center, width)[0])
        if value < best:
            best, witness = value, w
    # Report tiny order inversions explicitly. This is no enclosure of roundoff.
    if not np.isfinite([best, floor]).all():
        raise ArithmeticError("nonfinite power limits")
    raw = max(0., floor)
    return dict(lower_W=min(raw, best), upper_W=best, weights=witness.tolist(),
                inversion_W=max(0., raw-best))
