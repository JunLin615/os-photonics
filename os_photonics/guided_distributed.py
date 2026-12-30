"""Dissipation for an interpolated heat source and nodal optical response."""
from .guided_depth_cycle import _grid
from .guided_depth_floquet import _loss
from .guided_orbit_box import fixed_point
from .guided_contraction import _nodal_bound
from .guided_resistance import _resistance


def _moments(thermal, depth):
    """Joint Green matrix for values and integrals against cardinal polynomials."""
    import numpy as np
    from numpy.polynomial.legendre import leggauss, legvander, legint
    film = thermal["cap"]
    nodes, time = _resistance(thermal, depth)
    offset = nodes[-1, -1]
    resistance = film["thickness_m"]/(thermal["area_m2"]*film["conductivity_W_mK"])
    n = len(depth)
    # The resistance to the rear face is the common part. Inside the
    # film, integrate products of cumulative source functions over depth.
    # For a point source at x the cumulative is the step 1(t >= x).
    cardinal = np.linalg.inv(legvander(2*depth-1, n-1))
    primitive = legint(cardinal, lbnd=-1, scl=.5)
    second = legint(primitive, lbnd=-1, scl=.5)
    weights = primitive.sum(axis=0)
    cross = offset*weights+resistance*(second.sum(axis=0)-legvander(2*depth-1, n+1) @ second)
    x, w = leggauss(n+1)
    cum = legvander(x, n) @ primitive
    integrated = offset*np.outer(weights, weights)+resistance*(cum.T*(w/2)) @ cum
    return np.block([[nodes, cross], [cross.T, integrated]]), time, weights


def distributed(*, settings, inclusion, segments):
    """Estimate log norm with continuous deposition of a polynomial source."""
    import numpy as np
    if type(segments) is not int or segments <= 0:
        raise ValueError("need positive phase count")
    orbit = fixed_point(**settings, **inclusion)
    if orbit["status"] != "unique_discrete" or not orbit["in_range"]:
        return dict(status="unavailable", stage="base", orbit=orbit)
    degree = settings["degree"]
    d, _, quad = _grid(degree)
    depth = (1-np.cos(np.pi*np.arange(degree+1)/degree))/2
    gram, time, weights = _moments(settings["thermal"], depth)
    if min(weights) <= 0:
        return dict(status="unresolved_weights", orbit=orbit)
    try:
        root = np.linalg.cholesky(gram)
    except np.linalg.LinAlgError:
        return dict(status="unresolved_gram", orbit=orbit)
    rise = np.fft.rfft(orbit["center_K"]-settings["bath_K"], axis=0, norm="forward")
    base = dict(rise=rise[:settings["order"]+1], d=d, quad=quad)
    row = _nodal_bound(base, (np.arange(segments)+.5)/segments, segments,
                       settings, error_K=orbit["polynomial_error_K"])
    if row["status"] != "computed":
        return dict(status=row["status"], stage="perturbation", orbit=orbit)
    _, jac = _loss(settings["pump"], row["temperature"], d, row["power"])
    # With nodal x and integrated p, bound |p_i delta_ij x_j| via
    # (p_i² / w_i + w_i x_j²) delta_ij / 2.
    delta = row["variation"]
    n = len(depth)
    penalty = .5*np.column_stack((weights @ delta, delta.sum(axis=2)/weights))
    upper = np.eye(2*n)*penalty[:, :, None]
    upper[:, n:, :n] = .5*jac
    upper[:, :n, n:] = .5*jac.transpose(0, 2, 1)
    beta = np.maximum(0., np.linalg.eigvalsh(root.T @ upper @ root)[:, -1])
    if not np.isfinite(beta).all() or not np.isfinite(time) or time <= 0:
        return dict(status="unresolved_numerical", orbit=orbit)
    rate = (beta-1)/time if max(beta) < 1 else None
    return dict(status="computed", orbit=orbit, time_bound_s=time, relative_source=beta,
                rate_upper_per_s=rate, upper_form=upper)
