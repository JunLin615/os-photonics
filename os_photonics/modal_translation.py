"""Reference-origin change for a single azimuthal harmonic in vacuum."""
import numpy as np
from scipy.special import jv


def translated_power(*, incident_order, orders, wavelength_nm, offset_nm,
                     polar_cosines, ring_power_W):
    """Distribute quadrature ring powers over orders after a transverse shift.

    Each ring must originally have a single common angular order in the
    rotating polar basis. Supply watts including polar and azimuth weights.
    Use offset from old to new scatterer centre. Phase is discarded.
    """
    m = np.asarray(orders)
    u = np.asarray(polar_cosines, float)
    p = np.asarray(ring_power_W, float)
    offset = np.asarray(offset_nm, float)
    if (type(incident_order) is not int or m.ndim != 1 or not m.size
            or m.dtype.kind not in "iu" or len(np.unique(m)) != len(m)
            or abs(incident_order) > 10000 or np.any((m > 10000) | (m < -10000))
            or offset.shape != (2,) or not np.isfinite(offset).all()
            or not np.isfinite(wavelength_nm) or wavelength_nm <= 0
            or u.ndim != 1 or not len(u) or p.shape != u.shape or not np.all(abs(u) <= 1)
            or not np.isfinite(p).all() or np.any(p < 0)):
        raise ValueError("expected distinct integer modes, transverse offset and weighted rings")
    q = 2*np.pi*np.linalg.norm(offset)/wavelength_nm*np.sqrt(1-u*u)
    powers = p@np.square(jv(m.astype(int)-incident_order, q[:, None]))
    if not np.isfinite(powers).all():
        raise ArithmeticError("nonfinite translated power")
    return powers
