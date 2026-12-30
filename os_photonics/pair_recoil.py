"""Vacuum momentum and angular momentum by analytic direction integration."""
import numpy as np
from scipy.special import spherical_jn


def integrate(*, points_nm, polarization_nm3, wavelength_nm, irradiance_W_m2, counter, spin):
    """Sum ordered pairs with volume_recoil drive and polarization conventions."""
    r, p = np.asarray(points_nm, float), np.asarray(polarization_nm3, complex)
    if (r.ndim != 2 or not len(r) or r.shape[1] != 3 or p.shape != r.shape
            or not np.isfinite(r).all() or not np.isfinite(p).all()
            or not 0 < wavelength_nm < np.inf or not 0 < irradiance_W_m2 < np.inf
            or spin not in (-1, 1) or not np.isfinite(counter)):
        raise ValueError("expected finite Cartesian samples and vacuum drive")
    k = 2*np.pi/wavelength_nm
    scale = irradiance_W_m2*1e-18
    x = k*r
    pol = np.array([1, 1j*spin, 0])/np.sqrt(2)
    phase = np.exp(1j*x[:, 2])
    e = (phase+counter*phase.conj())[:, None]*pol
    axial = k*((phase.conj()-np.conj(counter)*phase)*(p@pol.conj())).imag
    removed = k*np.vdot(e, p).imag
    incoming = np.zeros_like(r)
    incoming[:, 2] = axial
    torque = np.cross(x, incoming).sum(axis=0)+k*np.cross(p, e.conj()).real.sum(axis=0)
    momentum = incoming.sum(axis=0)
    scattered = 0.
    constant = k**4/(4*np.pi)

    def dot(a, b):
        return np.einsum("...i,...i->...", a, b)

    # Block the conjugated source index. Pair separation is x_i - x_j.
    for start in range(0, len(r), 32):
        left = p[start:start+32, None, :].conj()
        dx = x[start:start+32, None, :]-x
        q = np.linalg.norm(dx, axis=2)
        safe = np.where(q == 0, 1., q)
        u = dx/safe[..., None]
        j0, j1, j2 = [spherical_jn(l, q) for l in range(3)]
        a, b = (2*j0-j2)/3, j2
        s, t = dot(left, u), dot(p, u)
        c = dot(left, p)
        scattered += constant*np.sum((a*c+b*s*t).real)
        # -i gradient of the projected Fourier integral. At zero
        # separation all terms vanish, including j2(q)/q.
        h = b/safe
        radial = (-j1+h)*c+(j1-5*h)*s*t
        grad = radial[..., None]*u+h[..., None]*(t[..., None]*left+s[..., None]*p)
        first = grad.imag.sum(axis=0)
        momentum -= constant*first.sum(axis=0)
        projected = a[..., None]*left+(b*s)[..., None]*u
        rotation = -np.cross(p, projected.sum(axis=0)).imag
        torque -= constant*(np.cross(x, first)+rotation).sum(axis=0)
    force = scale*momentum/299792458
    torque = scale*torque/(299792458*k*1e9)
    net = scale*(removed-scattered)
    if not np.isfinite(np.r_[force, torque, net]).all():
        raise ArithmeticError("unresolved pair integral")
    return dict(force_N=force, torque_vector_Nm=torque, net_W=net, scattering_W=scale*scattered)
