"""Small concentric isotropic spheres in vacuum, electric and magnetic admittance."""
from math import pi

import numpy as np


def _basis(z, order):
    """Riccati psi and chi=-zy and derivatives for l=1..order."""
    l = np.arange(order+1)
    z = np.asarray(z, complex)[..., None]
    term = z**(l+1)/np.cumprod((2*l+1).astype(float))
    psi = term.copy()
    for j in range(1, 25):
        term *= -z*z/(2*j*(2*l+2*j+1))
        psi += term
    chi = np.empty_like(psi)
    chi[..., :1] = np.cos(z)
    chi[..., 1:2] = np.cos(z)/z+np.sin(z)
    for j in range(1, order):
        chi[..., j+1] = (2*j+1)*chi[..., j]/z[..., 0]-chi[..., j-1]

    def derivative(y):
        return y[..., :-1]-l[1:]*y[..., 1:]/z

    return psi[..., 1:], derivative(psi), chi[..., 1:], derivative(chi)


def coefficients(*, wavelength_nm, radii_nm, indices, order):
    """Return a_l,b_l for one complex index per outer radius, exp(-i omega t)."""
    radii = np.asarray(radii_nm, float)
    n = np.asarray(indices, complex)
    if (radii.ndim != 1 or not len(radii) or n.shape != radii.shape
            or not 0 < wavelength_nm < np.inf or not np.all(np.diff(radii) > 0)
            or not np.all(np.isfinite(n)) or not np.all((n.real >= 1) & (n.imag >= 0))
            or type(order) is not int or not 1 <= order <= 16):
        raise ValueError("expected increasing radii, passive indices and orders 1..16")
    x = radii*(2*pi/wavelength_nm)
    if not (x[0] >= .1 and x[-1] <= 3 and np.all(abs(x*n) <= 4)):
        raise ValueError("require vacuum kr in [.1,3] and internal |nkr| <= 4")
    weights = np.column_stack([1/n, n])[:, :, None]
    p, dp, c, dc = _basis(n*x, order)
    a, da, b, db = _basis(n[1:]*x[:-1], order)
    # Transport a homogeneous pair (u, w u') rather than dividing by
    # u at each interface. Common Wronskian factors cancel in the ratio.
    u, v = p[0], weights[0]*dp[0]
    for j, w in enumerate(weights[1:]):
        reg = u*w*db[j]-v*b[j]
        irr = v*a[j]-u*w*da[j]
        u = reg*p[j+1]+irr*c[j+1]
        v = w*(reg*dp[j+1]+irr*dc[j+1])
        scale = np.maximum(abs(u), abs(v))
        if not np.all(scale > 0):
            raise ArithmeticError("unresolved interface state")
        u, v = u/scale, v/scale
    p, dp, c, dc = _basis(x[-1], order)
    regular = v*p-u*dp
    result = regular/(regular-1j*(v*c-u*dc))
    if not np.isfinite(result).all():
        raise ArithmeticError("unresolved scattering")
    return result


def standing(*, wavelength_nm, radii_nm, indices, order, nodes, angles_deg, counter,
             irradiance_W_m2, spin):
    """Circular drive and reverse copy with common lab polarization, center phase."""
    angles = np.asarray(angles_deg, float)
    if (angles.ndim != 1 or not np.all((angles >= 0) & (angles <= 180))
            or type(nodes) is not int or not 2 <= nodes <= 256 or spin not in (-1, 1)
            or not np.isfinite(counter) or not 0 < irradiance_W_m2 < np.inf):
        raise ValueError("invalid polar angles, quadrature, drive or spin")
    a, b = coefficients(wavelength_nm=wavelength_nm, radii_nm=radii_nm,
                        indices=indices, order=order)
    mu, weights = np.polynomial.legendre.leggauss(nodes)
    t = np.r_[1., -1., mu, np.cos(np.deg2rad(angles))]
    s1, s2 = np.zeros((2, len(t)), complex)
    prev, cur = np.zeros_like(t), np.ones_like(t)
    for l, (electric, magnetic) in enumerate(zip(a, b), 1):
        tau = l*t*cur-(l+1)*prev
        phase = (-1)**(l+1)*counter
        weight = (2*l+1)/(l*(l+1))
        e, m = weight*electric*(1+phase), weight*magnetic*(1-phase)
        s1 += e*cur+m*tau
        s2 += e*tau+m*cur
        prev, cur = cur, ((2*l+1)*t*cur-(l+1)*prev)/l

    factor = irradiance_W_m2*1e-18*pi/(2*pi/wavelength_nm)**2
    ext = 4*factor*np.array([s1[0].real, (counter.conjugate()*s1[1]).real])
    beam = slice(2, 2+nodes)
    power = weights*factor*(abs(s1[beam])**2+abs(s2[beam])**2)
    net = ext.sum()-power.sum()
    force = (ext[0]-ext[1]-mu@power)/299792458
    torque = spin*net*wavelength_nm/(2*pi*299792458e9)
    if not all(np.isfinite(v).all() for v in (s1, s2, net, force, torque)):
        raise ArithmeticError("nonfinite output")
    return dict(amplitude=np.column_stack((s1, s2))[2+nodes:],
                axial_N=force, net_W=net, torque_Nm=torque)
