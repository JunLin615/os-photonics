"""Spatial absorption rule for the complete sparse Green expansion."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from .graded_interior import electric
from .winding_green import spectrum, _waves, _basis


def sample(*, wavelength_nm, radius_nm, core, counter, spin, harmonics, order,
           radial, polar, azimuth, degrees, irradiance_W_m2):
    """Return volume samples for shell_heat.point_heat. Unit incident E."""
    if (not 0 < irradiance_W_m2 < np.inf or type(azimuth) is not int
            or type(order) is not int or azimuth < 2*order+1
            or any(type(n) is not int or not order+1 <= n <= 128 for n in (radial, polar))):
        raise ValueError("expected positive irradiance and resolved azimuth grid")
    u, w = leggauss(polar)
    # Cache the actual index samples, including for stateful callbacks.
    x, v = leggauss(radial)
    r = (x+3)/4
    changes = {j: np.asarray(fn(r[:, None], u[None, :]), complex) for j, fn in harmonics.items()}
    out = spectrum(wavelength_nm=wavelength_nm, radius_nm=radius_nm, core=core, counter=counter,
                   spin=spin, harmonics={j: (lambda a, b, c=c: c) for j, c in changes.items()},
                   order=order, radial=radial, polar=polar, degrees=degrees, cosines=u)
    phi = 2*np.pi*np.arange(azimuth)/azimuth
    k = 2*np.pi/wavelength_nm
    t = k*radius_nm*(x+1)/4
    s = np.sqrt(1-u*u)
    frame = np.stack([np.column_stack(a) for a in
                      ((s, 0*u, u), (u, 0*u, -s), (0*u, 1+0*u, 0*u))], axis=1)
    q = t[:, None, None]*frame[:, 0]/k
    e0 = electric(points_nm=q.reshape(-1, 3), radius_nm=radius_nm, wavelength_nm=wavelength_nm,
                  core=core, edge=core, counter=counter, jones=np.array([1, 1j*spin])/np.sqrt(2),
                  order=order)
    inner = {spin: e0.reshape(q.shape)}
    for row in out["regular"]:
        for m, (a, b) in row.items():
            l = np.arange(max(1, abs(m)), order+1)
            y, grad, curl = _basis(l, m, u)
            tm = _waves(l, t, core, False)[0]*a[:, None]
            te = _waves(l, t, core, True)[0]*b[:, None]
            er = -1j*((tm[..., 1]*np.sqrt(l*(l+1)))@y)/(core**2*t[:, None]**2)
            et = (np.einsum("tl,luc->tuc", tm[..., 0], grad)
                  +np.einsum("tl,luc->tuc", te[..., 0], curl))/t[:, None, None]
            field = np.concatenate([er[..., None], et], axis=-1)
            inner[m] = inner.get(m, 0)+np.einsum("tub,ubc->tuc", field, frame)
    outer = {}
    for row in out["electric_terms"]:
        for m, field in row.items():
            outer[m] = outer.get(m, 0)+field

    def expand(terms):
        return sum(f[..., None, :]*np.exp(1j*m*phi[:, None]) for m, f in terms.items())

    def rotate(f):
        a, b, c = np.moveaxis(f, -1, 0)
        return np.stack([a*np.cos(phi)-b*np.sin(phi), b*np.cos(phi)+a*np.sin(phi),
                         np.broadcast_to(c, a.shape[:-1]+(azimuth,))], axis=-1)

    points = rotate(np.concatenate([q, out["points_nm"]])[:, :, None, :])
    field = rotate(np.concatenate([expand(inner), expand(outer)]))
    n = core+sum(c[..., None]*np.exp(1j*j*phi) for j, c in changes.items())
    loss = np.concatenate([np.full(n.shape, (core**2).imag), (n*n).imag])
    if np.any(loss < 0):
        raise ArithmeticError("unresolved local passivity")
    density = k*irradiance_W_m2*1e-18*loss*np.sum(abs(field)**2, axis=-1)
    weights = np.outer(np.tile(v, 2)*np.r_[(x+1)/4, r]**2, w)*(radius_nm**3/4)*2*np.pi/azimuth
    volume = np.repeat(weights.ravel(), azimuth)
    heat = volume@density.ravel()
    if not np.isfinite(heat) or not np.isfinite(field).all():
        raise ArithmeticError("unresolved volume absorption")
    return dict(heat_W=float(heat), samples=dict(points_nm=points.reshape(-1, 3), weights_nm3=volume,
                electric=field.reshape(-1, 3), density_W_nm3=density.ravel()))
