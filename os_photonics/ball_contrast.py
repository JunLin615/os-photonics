"""Coherent far-field differences on matched spherical samples."""
import numpy as np

from .ball_spectrum import spectrum


def contrast(*, points_nm, weights_nm3, radius_nm, wavevectors_per_nm,
             material, background, field, reference_field, degree=None):
    """Fourier integral of the difference in electric polarization / (4π).

    Use N permittivities and N×3 complex fields in each state. Both share
    vacuum outside the sphere, incident amplitude, coordinates and phase.
    Wavevectors include 2π. Returns M×3 complex integrals in nm³.
    """
    points = np.asarray(points_nm, float)
    volume = np.asarray(weights_nm3, float)
    k = np.asarray(wavevectors_per_nm, float)
    if (points.ndim != 2 or points.shape[1] != 3 or not len(points)
            or volume.shape != (len(points),) or not np.all(volume > 0)
            or k.ndim != 2 or k.shape[1] != 3 or not len(k)
            or not all(np.isfinite(v).all() for v in (points, volume, k))
            or not np.isfinite(radius_nm) or radius_nm <= 0
            or np.any(np.linalg.norm(points, axis=1) > radius_nm*(1+1e-12))):
        raise ValueError("expected weighted sphere sites and finite wavevectors")

    def density(eps, e):
        eps, e = np.asarray(eps, complex), np.asarray(e, complex)
        if (eps.shape != volume.shape or e.shape != points.shape
                or not np.isfinite(eps).all() or not np.isfinite(e).all()):
            raise ValueError("expected permittivity and electric vector per site")
        return (eps[:, None]-1)*e/(4*np.pi)

    change = density(material, field)-density(background, reference_field)
    if degree is not None:
        return spectrum(points_nm=points, radius_nm=radius_nm, density=change,
                        weights=volume, wavevectors_per_nm=k, degree=degree)[0]
    result = np.exp(-1j*k@points.T)@(volume[:, None]*change)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite contrast integral")
    return result
