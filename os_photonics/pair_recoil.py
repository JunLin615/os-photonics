"""Vacuum momentum and angular momentum by analytic direction integration."""
import numpy as np
from scipy.special import spherical_jn


def integrate(*, points_nm, polarization_nm3, wavelength_nm, irradiance_W_m2, counter, spin,
              axial_gradient=False, flux_gradients=False):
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
    if axial_gradient:
        gradient = 1j*k*(phase-counter*phase.conj())[:, None]*pol
    if flux_gradients:
        net_derivative = 1j*k*e
        angular_derivative = spin*net_derivative
        generator = np.cross([0., 0., 1.], x)
        rotated = np.cross([0., 0., 1.], p)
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
        if axial_gradient:
            # Differentiate the ordered-pair mean with respect to p_i*.
            # Hermitian symmetry supplies the second equal real variation.
            uz = u[..., 2]
            deriv = ((-j1+h)*uz)[..., None]*p
            deriv += ((j1-5*h)*uz*t+h*p[:, 2])[..., None]*u
            deriv[..., 2] += h*t
            gradient[start:start+32] += 2j*constant*deriv.sum(axis=1)
        if flux_gradients:
            # C is the mean transverse kernel. Jz acting on the
            # outgoing field rotates both its vector and source position.
            section = slice(start, start+32)
            kernel_p = a[..., None]*p+(b*t)[..., None]*u
            net_derivative[section] -= 2*constant*kernel_p.sum(axis=1)
            du = dot(u, generator)
            orbital = ((-j1+h)*du)[..., None]*p
            orbital += ((j1-5*h)*du*t+h*dot(p, generator))[..., None]*u
            orbital += (h*t)[..., None]*generator
            vector = a[..., None]*rotated+(b*dot(u, rotated))[..., None]*u
            angular_derivative[section] += 2j*constant*(orbital-vector).sum(axis=1)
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
    result = dict(force_N=force, torque_vector_Nm=torque, net_W=net, scattering_W=scale*scattered)
    if axial_gradient:
        result["gradient_N_nm3"] = scale*gradient/299792458
        # |n_z| <= 1. Each transverse ray projector has norm one,
        # and its angular integral is 8π/3 times the identity.
        result["quadratic_N_nm6"] = scale*k**4*len(p)/(6*np.pi*299792458)
        if not (np.isfinite(result["gradient_N_nm3"]).all() and np.isfinite(result["quadratic_N_nm6"])):
            raise ArithmeticError("unresolved sensitivity")
    if flux_gradients:
        result["gradient_W_nm3"] = scale*net_derivative
        result["gradient_Nm_nm3"] = scale*angular_derivative/(299792458*k*1e9)
        if not all(np.isfinite(result[key]).all() for key in ("gradient_W_nm3", "gradient_Nm_nm3")):
            raise ArithmeticError("unresolved flux sensitivity")
    return result
