"""Thermal sheet transfer from a finite homogeneous coating to the support."""

from .film_loads import _finite


def cap_response(*, support_argument, support_resistance, lateral_per_m2, omega, thickness_m,
                 conductivity_W_mK, capacity_J_m3K, contact_m2K_W):
    """Return per-incident-flux thermal responses of lateral cosine orders.

    support_argument is the complex diffusion wavenumber times height,
    support_resistance the support height divided by conductivity.
    Heat flows from the exposed surface into the coating and support.
    """
    import numpy as np

    if (not all(_finite(x) and x > 0 for x in
                (support_resistance, thickness_m, conductivity_W_mK, capacity_J_m3K))
            or not all(_finite(x) and x >= 0 for x in (contact_m2K_W, omega))):
        raise ValueError("need positive thermal constants and nonnegative contact and frequency")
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
    # Scale out cosh(b) and evaluate (1-sech b)/b² without cancellation.
    dc = tanhc(b)
    sech = 2*np.exp(-b)/(1+np.exp(-2*b))
    denominator = 1+base*thickness_m*(conductivity_W_mK*lateral+1j*omega*capacity_J_m3K)*dc
    flux = sech/denominator
    mean = dc*(base+.5*resistance*tanhc(b/2))/denominator
    top = (base+resistance*dc)/denominator
    result = dict(flux_ratio=flux, mean_m2K_W=mean, top_m2K_W=top, support_m2K_W=z*flux)
    if not all(np.isfinite(x).all() for x in result.values()):
        raise ValueError("nonfinite cap response")
    return result
