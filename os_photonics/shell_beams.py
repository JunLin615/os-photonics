"""Coherent incident fields for the vector spherical shell solver."""
import numpy as np


def cone(*, wavelength_nm, power_W, na, basis, charge, focus_nm, radial, azimuth):
    """Uniform complex amplitude per steradian in vacuum about +z."""
    focus = np.asarray(focus_nm, float)
    if (not all(np.isfinite(x) and x > 0 for x in (wavelength_nm, power_W, na))
            or na > 1 or basis not in ("radial", "azimuthal")
            or focus.shape != (3,) or not np.isfinite(focus).all()
            or any(type(v) is not int for v in (charge, radial, azimuth))
            or radial < 2 or azimuth < 2*abs(charge)+3):
        raise ValueError("expected positive power, NA in (0,1] and sampled transverse pupil")
    v, w = np.polynomial.legendre.leggauss(radial)
    angle = np.arcsin(na)
    t = (1+v[:, None])*angle/2
    phi = np.arange(azimuth)*2*np.pi/azimuth
    c, s = np.cos(t), np.sin(t)
    rays = np.stack([s*np.cos(phi), s*np.sin(phi), c+np.zeros_like(phi)], axis=-1)
    east = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=-1)
    polarization = np.cross(east, rays) if basis == "radial" else east
    solid_angle = 4*np.pi*np.sin(angle/2)**2
    weights = w[:, None]*(angle/2)*s*(2*np.pi/azimuth)
    phase = charge*phi-(2*np.pi/wavelength_nm)*(rays@focus)
    field = polarization*(weights*np.exp(1j*phase)/np.sqrt(solid_angle))[..., None]
    return dict(wavelength_nm=wavelength_nm, irradiance_W_m2=power_W/(wavelength_nm*1e-9)**2,
                waves=(rays.reshape(-1, 3), field.reshape(-1, 3)))


def incident(waves, positions, *, moments=False):
    """Normalized electric and magnetic fields at dimensionless k*r points."""
    rays, e = np.asarray(waves[0], float), np.asarray(waves[1], complex)
    points = np.asarray(positions, float)
    if (rays.ndim != 2 or not len(rays) or rays.shape[1] != 3 or e.shape != rays.shape
            or points.ndim != 2 or points.shape[1] != 3
            or not all(np.isfinite(a).all() for a in (rays, e, points))
            or not np.allclose(np.linalg.norm(rays, axis=1), 1, atol=1e-12, rtol=0)
            or np.any(abs(np.sum(rays*e, axis=1)) > 1e-12*np.linalg.norm(e, axis=1))):
        raise ValueError("expected unit directions and transverse complex field triples")
    source = np.column_stack([e, np.cross(rays, e)])
    if moments:
        source = (np.column_stack([np.ones(len(rays)), rays])[:, :, None]
                  *source[:, None, :]).reshape(len(rays), -1)
    out = np.zeros((len(points), source.shape[1]), complex)
    for i in range(0, len(rays), 512):
        out += np.exp(1j*points@rays[i:i+512].T)@source[i:i+512]
    if moments:
        out = out.reshape(len(points), 4, 6).transpose(1, 0, 2)
    return np.split(out, 2, axis=-1)
