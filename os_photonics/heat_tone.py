"""Temperature phasors of absorbed point powers in a homogeneous slab."""
import numpy as np


def kernels(*, depth_m, thickness_m, area_m2, conductivity_W_mK, capacity_J_m3K, frequency_Hz):
    """K/W for volume and insulated-face averages, exp(+i omega t).

    Depth starts at the isothermal face. All other faces are insulated.
    Cross section and thermal coefficients must be constant.
    """
    z = np.asarray(depth_m, float)
    L, A, k, C, f = thickness_m, area_m2, conductivity_W_mK, capacity_J_m3K, frequency_Hz
    if (not np.isfinite([L, A, k, C, f]).all() or min(L, A, k, C) <= 0 or f < 0
            or z.ndim != 1 or not len(z) or not np.all((0 <= z) & (z <= L))):
        raise ValueError("expected positive slab parameters, nonnegative frequency and covered depths")
    if f == 0:
        result = np.stack([z*(L-z/2)/(k*A*L), z/(k*A)]).astype(complex)
    else:
        q = np.sqrt(2j*np.pi*f*C/k)
        # Avoid subtracting nearly equal coshes at low frequencies and
        # avoid growing exponentials at short diffusion lengths.
        common = k*A*(1+np.exp(-2*q*L))
        mean = (np.expm1(-q*z)/q)*(np.expm1(-q*(2*L-z))/q)/(common*L)
        face = -np.exp(-q*(L-z))*(np.expm1(-2*q*z)/q)/common
        result = np.stack([mean, face])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite thermal kernel")
    return result
