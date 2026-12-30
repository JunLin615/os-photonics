"""A thermal supersolution for bounded nonnegative incident power."""
from .guided_green_bound import green_bound
from .film_loads import _finite


def invariant(*, pump, thermal, bath_K, ceiling_K, power_limit_W, segments, guard_K):
    """Compare a stationary thermal supersolution with the material ceiling.

    Start at the bath or in the order interval below this profile and
    above the bath, including the support. Instantaneous optics only.
    """
    import numpy as np
    if (not _finite(bath_K) or not _finite(ceiling_K) or not bath_K < ceiling_K
            or not _finite(power_limit_W) or power_limit_W < 0 or not _finite(guard_K) or guard_K <= 0):
        raise ValueError("check temperature interval, power and guard")
    row = green_bound(pump=pump, thermal=thermal, interval_K=[bath_K, ceiling_K], segments=segments)
    if row["status"] != "computed":
        return row
    # The imaginary permittivity is twice the product of two positive
    # linear functions. Bound each by its larger endpoint value.
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    indices = complex(*pump["n"])+slope*(np.array([bath_K, ceiling_K])-pump["reference_K"])
    loss = 2*max(indices.real)*max(indices.imag)
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    heat = power_limit_W*b*loss*row["field_upper"]**2/segments
    area, cap = thermal["area_m2"], thermal["cap"]
    film = cap["thickness_m"]/(area*cap["conductivity_W_mK"])
    rear = thermal["height_m"]/(area*thermal["conductivity_W_mK"])
    contact = cap["contact_m2K_W"]/area
    # Flux grows linearly across each uniformly heated segment.
    flux = np.r_[0., np.cumsum(heat)]
    support_front = bath_K+rear*flux[-1]
    drop = .5*(flux[1:]+flux[:-1])*film/segments
    profile = support_front+contact*flux[-1]+np.r_[np.cumsum(drop[::-1])[::-1], 0.]
    if not np.isfinite(profile).all():
        return dict(status="unresolved_numerical")
    slack = float(ceiling_K-profile[0])
    return dict(status="invariant" if slack > guard_K else "unresolved_ceiling",
                slack_K=slack, heat_W=heat, flux_W=flux, film_K=profile,
                support_front_K=float(support_front), relative_source=power_limit_W*row["relative_source_per_W"])
