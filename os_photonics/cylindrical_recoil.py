"""Azimuthal modes of outgoing vacuum electric dipoles. Requires SciPy."""
from math import pi, isfinite

import numpy as np
from scipy.special import jv

from .vacuum_stress import _unit, _complex


def amplitudes(*, moments, wavelength_nm, direction, nodes, cutoff):
    """Return m, cos(theta), solid-angle weights, and complex (theta, phi) nm.

    The last array has shape (nodes, 2*cutoff+1, 2). The transverse x
    axis is the normalized cross of the least aligned unit axis with
    direction (ties in x,y,z order). Positions are relative to the origin.
    """
    if (not isfinite(wavelength_nm) or wavelength_nm <= 0 or type(nodes) is not int
            or not 2 <= nodes <= 128 or type(cutoff) is not int or not 1 <= cutoff <= 128):
        raise ValueError("use positive wavelength, 2–128 nodes and cutoff 1–128")
    z = _unit(direction)
    x = np.cross(np.eye(3)[np.argmin(abs(z))], z)
    x /= np.linalg.norm(x)
    frame = np.stack([x, np.cross(z, x), z])
    r = np.asarray([s["center_nm"] for s in moments], dtype=float)
    p = _complex([s["moment_nm3"] for s in moments])
    if not len(r) or r.shape != p.shape or r.shape != (len(moments), 3) or not np.isfinite(r).all():
        raise ValueError("expected finite dipole triples")
    X, Y, Z = (r@frame.T).T
    dx, dy, dz = (p@frame.T).T
    k = 2*pi/wavelength_nm
    radius = k*np.hypot(X, Y)
    m = np.arange(-cutoff-1, cutoff+2)[:, None]
    phase = np.exp(-1j*m*(np.arctan2(Y, X)+pi/2))
    mu, weights = np.polynomial.legendre.leggauss(nodes)
    field = np.empty((nodes, 2*cutoff+1, 2), complex)
    for i, u in enumerate(mu):
        rho = np.sqrt(1-u*u)
        # Cartesian Fourier coefficients of exp(-ik n.r) at orders m±1.
        kernel = jv(m, rho*radius)*phase*np.exp(-1j*u*k*Z)
        plus = kernel[:-2]@((dx-1j*dy)/2)
        minus = kernel[2:]@((dx+1j*dy)/2)
        field[i, :, 0] = u*(plus+minus)-rho*(kernel[1:-1]@dz)
        field[i, :, 1] = 1j*(plus-minus)
    field *= k*k
    if not np.isfinite(field).all():
        raise ArithmeticError("nonfinite cylindrical amplitudes")
    return m[1:-1, 0], mu, weights*(2*pi), field
