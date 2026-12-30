"""Reciprocal amplitude gradients on the graded sphere. Requires SciPy."""
import numpy as np
from .graded_interior import electric


def quadrature(radius_nm, radial, polar, azimuth):
    """Return Cartesian points and volume weights in nm and nm³."""
    if not (np.isfinite(radius_nm) and radius_nm > 0 and
            all(type(i) is int and i >= 2 for i in (radial, polar, azimuth))):
        raise ValueError("use a positive radius and integer sample counts >=2")
    v, a = np.polynomial.legendre.leggauss(radial)
    u, b = np.polynomial.legendre.leggauss(polar)
    r = np.concatenate([1+v, 3+v])*radius_nm/4
    phi = 2*np.pi*np.arange(azimuth)/azimuth
    rho = r[:, None, None]*np.sqrt(1-u[None, :, None]**2)
    z = r[:, None, None]*u[None, :, None]
    x, y = rho*np.cos(phi), rho*np.sin(phi)
    points = np.stack((x, y, np.broadcast_to(z, x.shape)), axis=-1)
    weights = (radius_nm/4)*(2*np.pi/azimuth)*np.outer(np.tile(a, 2)*r**2, b)
    return points.reshape(-1, 3), np.repeat(weights.ravel(), azimuth)


def kernel(*, points_nm, wavelength_nm, radius_nm, core, edge, direction, analyzer,
           jones=(1, 0), counter=0j, order=12):
    """Return the derivative density of -ik analyzer† F per unit relative ε.

    F is the vector coefficient (nm) of exp(ikr)/r, with r in nm.
    Integrate the product with a scalar permittivity change over nm³.
    The analyzer is a unit complex Cartesian vector transverse to direction.
    """
    u = np.asarray(direction)
    c = np.asarray(analyzer, complex)
    if (u.shape != (3,) or not np.isrealobj(u) or c.shape != (3,)
            or not abs(np.linalg.norm(u)-1) <= 1e-12
            or not abs(np.linalg.norm(c)-1) <= 1e-12 or not abs(c@u) <= 1e-12):
        raise ValueError("expected unit direction and unit transverse analyzer")
    z = -u.astype(float)
    x = np.cross(np.eye(3)[np.argmin(abs(z))], z)
    x /= np.linalg.norm(x)
    frame = np.stack((x, np.cross(z, x), z))
    args = dict(wavelength_nm=wavelength_nm, radius_nm=radius_nm,
                core=core, edge=edge, order=order)
    forward = electric(points_nm=points_nm, jones=jones, counter=counter, **args)
    reverse = electric(points_nm=np.asarray(points_nm)@frame.T,
                       jones=frame[:2]@c.conj(), **args)@frame
    # Lorentz reciprocity uses the unconjugated product in the same medium.
    k = 2*np.pi/wavelength_nm
    return (-1j*k**3/(4*np.pi))*np.sum(forward*reverse, axis=1)


def radial_slopes(*, radius_nm, wavelength_nm, host, counter, cosines,
                  radial, polar, azimuth, index_profile):
    """Standing S1,S2 slopes for n=host+d*index_profile(r/R) at d=0.

    index_profile is a vectorized scalar profile. Polar cosines are in
    the beam frame. The volume rule splits at half the sphere radius.
    """
    mu = np.asarray(cosines, float)
    if mu.ndim != 1 or not len(mu) or not np.all(abs(mu) <= 1):
        raise ValueError("expected a list of polar cosines")
    pts, w = quadrature(radius_nm, radial, polar, azimuth)
    g = np.asarray(index_profile(np.linalg.norm(pts, axis=1)/radius_nm), complex)
    if g.shape != w.shape or not np.isfinite(g).all():
        raise ValueError("expected a finite radial sample per volume point")
    params = dict(points_nm=pts, wavelength_nm=wavelength_nm, radius_nm=radius_nm,
                  core=host, edge=host, counter=counter)
    scale = w*2*host*g
    rows = []
    for c in mu:
        s = np.sqrt(1-c*c)
        direction = [s, 0, c]
        rows.append([scale@kernel(**params, direction=direction, jones=jones, analyzer=a)
                     for jones, a in [((0, 1), [0, 1, 0]), ((1, 0), [c, 0, -s])]])
    result = np.asarray(rows)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite radial amplitude slope")
    return result
