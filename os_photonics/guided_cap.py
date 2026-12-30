"""Thermal sheet transfer from a finite homogeneous coating to the support."""

from .film_loads import _finite


def cap_response(*, support_argument, support_resistance, lateral_per_m2, omega, thickness_m,
                 conductivity_W_mK, capacity_J_m3K, contact_m2K_W, slices=None, source_depth_m=0.):
    """Return per-incident-flux thermal responses of lateral cosine orders.

    support_argument is the complex diffusion wavenumber times height,
    support_resistance the support height divided by conductivity.
    The heat sheet lies source_depth_m inward from the exposed face.
    Optional slice means are yielded from the exposed side inward.
    """
    import numpy as np

    if (not all(_finite(x) and x > 0 for x in
                (support_resistance, thickness_m, conductivity_W_mK, capacity_J_m3K))
            or not all(_finite(x) and x >= 0 for x in (contact_m2K_W, omega))):
        raise ValueError("need positive thermal constants and nonnegative contact and frequency")
    if not _finite(source_depth_m) or not 0 <= source_depth_m <= thickness_m:
        raise ValueError("heat sheet outside coating")
    a, lateral = np.asarray(support_argument, complex), np.asarray(lateral_per_m2, float)
    if (a.shape != lateral.shape or not np.isfinite(a).all() or not np.isfinite(lateral).all()
            or np.any(lateral < 0) or np.any(a.real < 0) or np.any(a.imag < 0)):
        raise ValueError("need matching diffusion arguments and squared lateral wavenumbers")

    def tanhc(v):
        return np.divide(np.tanh(v), v, out=np.ones_like(v), where=v != 0)

    z = support_resistance*tanhc(a)
    base = z+contact_m2K_W
    resistance = thickness_m/conductivity_W_mK
    b = thickness_m*np.sqrt(lateral+1j*omega*capacity_J_m3K/conductivity_W_mK)
    # Use homogeneous solutions scaled by the growing exponential
    # from the contact (left) and the insulated face (right).
    def scaled_sinhc(v):
        return np.divide(-np.expm1(-2*v), 2*v, out=np.ones_like(v), where=v != 0)

    def left(t):
        return base*(1+np.exp(-2*b*t))/2+resistance*t*scaled_sinhc(b*t)

    def right(t):
        return (1+np.exp(-2*b*(1-t)))/2

    s = 1-source_depth_m/thickness_m
    denominator = right(0)*(1+base*thickness_m*(conductivity_W_mK*lateral
                            +1j*omega*capacity_J_m3K)*tanhc(b))
    flux = np.exp(-b*s)*right(s)/denominator
    top = np.exp(-b*(1-s))*left(s)/denominator
    low, high = right(s)/denominator, left(s)/denominator

    def integral(u, v, below):
        length = v-u
        if length <= 0:
            return 0.
        center = (u+v)/2
        factor = length*scaled_sinhc(b*length/2)
        if below:
            return factor*low*left(center)*np.exp(-b*(s-v))
        return factor*high*right(center)*np.exp(-b*(u-s))

    def cell(u, v):
        # Split any interval crossing the derivative jump.
        return (integral(u, min(s, v), True)+integral(max(s, u), v, False))/(v-u)

    mean = cell(0., 1.)
    result = dict(flux_ratio=flux, mean_m2K_W=mean, top_m2K_W=top, support_m2K_W=z*flux)
    if not all(np.isfinite(x).all() for x in result.values()):
        raise ValueError("nonfinite cap response")
    if slices is not None:
        if type(slices) is not int or slices < 1:
            raise ValueError("need a positive integer number of thermal slices")
        result["slices_m2K_W"] = (cell((i-1)/slices, i/slices) for i in range(slices, 0, -1))
    return result
