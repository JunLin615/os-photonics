"""Reciprocal readout for a single signed index harmonic in a half-radius shell."""
import numpy as np
from .graded_interior import electric


def grid(radius_nm, radial, polar):
    """Return (points_nm, weights_nm3) at phi=0, including full azimuth weight."""
    if (not np.isfinite(radius_nm) or radius_nm <= 0
            or any(type(n) is not int or n < 2 for n in (radial, polar))):
        raise ValueError("positive radius and integer Gauss orders >=2 required")
    v, a = np.polynomial.legendre.leggauss(radial)
    u, b = np.polynomial.legendre.leggauss(polar)
    r = radius_nm*(3+v)/4
    x = np.outer(r, np.sqrt(1-u*u))
    p = np.column_stack([x.ravel(), np.zeros(x.size), np.outer(r, u).ravel()])
    w = 2*np.pi*radius_nm/4*np.outer(a*r*r, b)
    return p, w.ravel()


def rotate(field, mode, angles):
    """Cartesian beam-frame values at phi=0 to (angle, point, xyz)."""
    f = np.asarray(field, complex)
    t = np.asarray(angles, float)
    if (f.ndim != 2 or not len(f) or f.shape[1] != 3 or type(mode) is not int
            or t.ndim != 1 or not len(t) or not np.isfinite(f).all() or not np.isfinite(t).all()):
        raise ValueError("expected finite Cartesian vectors, integer mode and angles in radians")
    c, s = np.cos(t)[:, None], np.sin(t)[:, None]
    x, y, z = f.T
    lab = np.stack([c*x-s*y, s*x+c*y, np.broadcast_to(z, (len(t), len(f)))], axis=-1)
    return lab*np.exp(1j*mode*t)[:, None, None]


def receiver(*, points_nm, weights_nm3, radius_nm, wavelength_nm, core,
             cosines, azimuth, order):
    """Weighted reciprocal kernel for a uniform passive sphere.

    Output axes are outgoing cosine, theta/phi, source azimuth, site, xyz.
    The integration weights include 2π and lengths are in nm.
    """
    p = np.asarray(points_nm, float)
    w = np.asarray(weights_nm3, float)
    mu = np.asarray(cosines, float)
    if (p.ndim != 2 or not len(p) or p.shape[1] != 3 or w.shape != (len(p),)
            or not np.isfinite(w).all() or np.any(w <= 0) or np.any(p[:, 1] != 0)
            or np.any(p[:, 0] < 0) or np.any(np.linalg.norm(p, axis=1) < radius_nm/2)
            or mu.ndim != 1 or not len(mu) or not np.all(abs(mu) <= 1)
            or type(azimuth) is not int or azimuth < 2):
        raise ValueError("expected positive meridian, shell weights, cosines and azimuth count")
    phi = 2*np.pi*np.arange(azimuth)/azimuth
    q = rotate(p, 0, phi).real.reshape(-1, 3)
    kernel = np.empty((len(mu), 2, azimuth, len(p), 3), complex)
    for i, u in enumerate(mu):
        s = np.sqrt(1-u*u)
        frame = np.array([[u, 0, -s], [0, -1, 0], [-s, 0, -u]])
        for j, pol in enumerate(((1, 0), (0, -1))):
            f = electric(points_nm=q@frame.T, radius_nm=radius_nm, wavelength_nm=wavelength_nm,
                         core=core, edge=core, jones=pol, order=order)
            kernel[i, j] = (f@frame).reshape(azimuth, -1, 3)
    k = 2*np.pi/wavelength_nm
    kernel *= (k*k/(4*np.pi*azimuth))*w[:, None]
    return kernel


def readout(*, kernel, core, spin, winding, delta_index, electric_terms):
    """Return modes and complex theta,phi far coefficients in nm for degrees 1..L.

    Supply electric_terms[0:L] from the same index step. Assumes one
    signed azimuthal winding throughout the shell and a circular drive.
    """
    f = np.asarray(electric_terms, complex)
    g = np.asarray(delta_index, complex)
    h = np.asarray(kernel, complex)
    if (type(spin) is not int or abs(spin) != 1 or type(winding) is not int or winding == 0
            or f.ndim != 3 or not len(f) or f.shape[2] != 3 or g.shape != (f.shape[1],)
            or h.ndim != 5 or h.shape[1] != 2 or h.shape[3:] != f.shape[1:]
            or not h.size or not all(np.isfinite(v).all() for v in (core, g, f, h))):
        raise ValueError("incompatible meridian data or signed modes")
    angles = 2*np.pi*np.arange(h.shape[2])/h.shape[2]
    modes = [spin+j*winding for j in range(1, len(f)+1)]
    if h.shape[2] <= 2*max(map(abs, modes)):
        raise ValueError("insufficient azimuth samples for requested modes")
    out = []
    for i, m in enumerate(modes):
        source = (2*core*g)[:, None]*f[i]
        if i:
            source += (g*g)[:, None]*f[i-1]
        out.append(np.einsum("ijapc,apc->ij", h, rotate(source, m, angles)))
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite reciprocal integral")
    return modes, np.stack(out)
