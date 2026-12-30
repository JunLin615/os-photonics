"""Counterpropagating Jones pairs for weak angular shells (NumPy, SciPy)."""
import numpy as np
from .green_stress import series, radiation


def basis(**settings):
    """Four standing-wave Green series at unit field, same origin and lab axes."""
    return {(s, t): series(spin=s, counter=t, **settings)
            for s in (-1, 1) for t in (-1, 1)}


def illuminate(*, channels, forward, reverse, degree):
    """Superpose complex Cartesian xy fields before computing outgoing power.

    Supply the unmodified result of basis(). Irradiance scales a unit vector.
    """
    fields = np.asarray([forward, reverse], complex)
    if fields.shape != (2, 2) or not np.isfinite(fields).all():
        raise ValueError("expected two finite xy field pairs")
    if set(channels) != {(-1, -1), (-1, 1), (1, -1), (1, 1)}:
        raise ValueError("need four standing waves")
    terms = 0
    for (s, t), channel in channels.items():
        if channel["counter"] != t or channel["spin"] != s:
            raise ValueError("channel basis mismatch")
        # Invert the sum and difference standing waves for each lab spin.
        x, y = fields[0]+t*fields[1]
        terms = terms + (x-1j*s*y)/(2*np.sqrt(2))*channel["terms_nm"]
    result = radiation(expansion=dict(channels[1, 1], terms_nm=terms), degree=degree)
    # surface_stress uses the explicit waves instead of the circular defaults.
    result["radiation"].update(counter=0j, spin=1,
                               waves=(np.array([[0, 0, 1], [0, 0, -1]]),
                                      np.pad(fields, ((0, 0), (0, 1)))))
    if not np.isfinite(result["power_W"]).all():
        raise ArithmeticError("nonfinite scattered power")
    return result


def phase_bounds(samples, center_rad, half_width_rad):
    """Component extrema for quadratic observables of E0 + exp(i phi) E1.

    First axis samples phases 0, pi/2, pi, 3pi/2. Returns low and high.
    """
    values = np.asarray(samples, float)
    if (not values.ndim or len(values) != 4 or not np.isfinite(values).all()
            or not np.isfinite(center_rad) or not 0 <= half_width_rad < np.inf):
        raise ValueError("expected finite quadratures, center and nonnegative width")
    offset = values.mean(axis=0)
    a, b = (values[:2]-values[2:])/2
    amplitude = np.hypot(a, b)
    delta = center_rad-np.arctan2(b, a)
    d = np.abs(np.arctan2(np.sin(delta), np.cos(delta)))
    lo = offset+amplitude*np.cos(np.minimum(np.pi, d+half_width_rad))
    hi = offset+amplitude*np.cos(np.maximum(0, d-half_width_rad))
    if not np.isfinite([lo, hi]).all():
        raise ArithmeticError("nonfinite phase bounds")
    return np.stack([lo, hi])


def mirror_quadratures(samples, parity):
    """Project samples at phases 0, pi/2, pi, 3pi/2 onto f(pi-phi)=parity*f(phi).

    For opposed equal x,y inputs, a z-reflection symmetric target and
    rotation order >=3. Supply -1 for axial force and +1 for axial torque,
    net power and total power outside m=±1. No symmetry detection.
    """
    a = np.asarray(samples, float)
    signs = np.asarray(parity, float)
    if (not a.ndim or len(a) != 4 or not np.isfinite(a).all()
            or signs.shape != a.shape[1:] or not np.isin(signs, [-1, 1]).all()):
        raise ValueError("expected four phase rows and one parity sign per observable")
    return .5*a+.5*signs*a[[2, 1, 0, 3]]
