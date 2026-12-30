"""Continuous thermal perturbation energy with discrete optical point heating."""
from .guided_depth_cycle import _grid
from .guided_depth_floquet import _loss
from .guided_orbit_box import fixed_point
from .guided_contraction import _nodal_bound


def _resistance(thermal, depth):
    import numpy as np
    film = thermal["cap"]
    area = thermal["area_m2"]
    rf = film["thickness_m"]/(area*film["conductivity_W_mK"])
    rs = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    rc = film["contact_m2K_W"]/area
    cf = film["thickness_m"]*area*film["capacity_J_m3K"]
    cs = thermal["height_m"]*area*thermal["capacity_J_m3K"]
    # The Green matrix in resistance distance from the fixed bath.
    remaining = rs+rc+rf*(1-depth)
    gram = np.minimum.outer(remaining, remaining)
    return gram, cf*(rs+rc+rf/2)+cs*rs/2


def resistance(*, settings, inclusion, segments):
    """Upper bounds on the thermal source relative to conduction.

    Retain the optical nodes as point sources. The rate bound is
    provided only when every segment is dissipative.
    """
    import numpy as np
    if type(segments) is not int or segments <= 0:
        raise ValueError("need positive phase count")
    orbit = fixed_point(**settings, **inclusion)
    if orbit["status"] != "unique_discrete" or not orbit["in_range"]:
        return dict(status="unavailable", stage="base", orbit=orbit)
    degree = settings["degree"]
    d, _, quad = _grid(degree)
    depth = (1-np.cos(np.pi*np.arange(degree+1)/degree))/2
    gram, time = _resistance(settings["thermal"], depth)
    root = np.linalg.cholesky(gram)
    rise = np.fft.rfft(orbit["center_K"]-settings["bath_K"], axis=0, norm="forward")
    base = dict(rise=rise[:settings["order"]+1], d=d, quad=quad)
    row = _nodal_bound(base, (np.arange(segments)+.5)/segments, segments,
                       settings, error_K=orbit["polynomial_error_K"])
    if row["status"] != "computed":
        return dict(status=row["status"], stage="perturbation", orbit=orbit)
    _, jac = _loss(settings["pump"], row["temperature"], d, row["power"])
    weighted = quad[None, :, None]*jac
    symmetric = .5*(weighted+weighted.transpose(0, 2, 1))
    upper = symmetric+row["diagonal"][:, :, None]*np.eye(len(d))
    # With G=L L^T and nodal values L u, the minimum conduction
    # dissipation is |u|². Negative eigenvalues cannot control fields
    # that vanish identically at the sampled points.
    beta = np.maximum(0., np.linalg.eigvalsh(root.T @ upper @ root)[:, -1])
    if not np.isfinite(beta).all() or not np.isfinite(time) or time <= 0:
        return dict(status="unresolved_numerical", orbit=orbit)
    rate = (beta-1)/time if max(beta) < 1 else None
    return dict(status="computed", orbit=orbit, time_bound_s=time, relative_source=beta,
                rate_upper_per_s=rate)
