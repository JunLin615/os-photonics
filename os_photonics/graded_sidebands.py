"""Leading angular sidebands for regular transverse index harmonics."""
import numpy as np
from .graded_sensitivity import quadrature, kernel


def derivative(*, radius_nm, wavelength_nm, core, edge, counter, spin,
               harmonics, radial, polar, azimuth, outgoing, order=12, radial_profile=None):
    """Return m, outgoing cosines and weights, and dF/dd in nm.

    For each positive j use n = n_base + d Re[((x+i y)/R)^j].
    Optional radial_profile(r/R) multiplies the real perturbation.
    Columns in m and field are ordered -j,+j for each input j.
    Field axes are outgoing node, channel, theta/phi polarization.
    """
    j = np.asarray(harmonics)
    if (j.ndim != 1 or not len(j) or j.dtype.kind not in "iu"
            or j.min() < 1 or j.max() > 32 or len(np.unique(j)) != len(j)
            or type(spin) is not int or spin not in (-1, 1)
            or type(outgoing) is not int or outgoing < 2):
        raise ValueError("use distinct harmonics 1–32, spin ±1 and >=2 outgoing nodes")
    points, w = quadrature(radius_nm, radial, polar, azimuth)
    n = core+(edge-core)*np.maximum(0, 2*np.linalg.norm(points, axis=1)/radius_nm-1)
    h = (points[:, 0]+1j*points[:, 1])/radius_nm
    # Two azimuthal components of dn/dd have weight 1/2, cancelling
    # the 2 in dε/dd. Integrate each separately in the φ=0 meridian.
    powers = h[None, :]**j[:, None]
    modes = np.stack([powers.conj(), powers], axis=1).reshape(-1, len(h))*(w*n)
    if radial_profile is not None:
        envelope = np.asarray(radial_profile(np.linalg.norm(points, axis=1)/radius_nm))
        if (envelope.shape != w.shape or not np.isrealobj(envelope)
                or not np.isfinite(envelope).all()):
            raise ValueError("expected one real envelope value per site")
        modes *= envelope
    m = spin+np.outer(j.astype(int), [-1, 1]).ravel()
    mu, weights = np.polynomial.legendre.leggauss(outgoing)
    field = np.empty((outgoing, len(m), 2), complex)
    args = dict(points_nm=points, wavelength_nm=wavelength_nm, radius_nm=radius_nm,
                core=core, edge=edge, jones=np.array([1, 1j*spin])/np.sqrt(2),
                counter=counter, order=order)
    for i, u in enumerate(mu):
        s = np.sqrt(1-u*u)
        for a, c in enumerate(([u, 0, -s], [0, 1, 0])):
            field[i, :, a] = modes@kernel(direction=[s, 0, u], analyzer=c, **args)
    return m, mu, 2*np.pi*weights, field*(1j*wavelength_nm/(2*np.pi))
