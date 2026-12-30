"""Project prescribed vacuum electric dipoles into shell far-field modes."""
import numpy as np
from .vector_shell import _angular


def project(*, points_nm, moments_nm3, wavelength_nm, order, polar, azimuth):
    """Return complex U_nm,V_nm arrays, ordered by increasing l then m.

    Cartesian positions and electric dipoles use the same right-handed lab
    frame as vector_shell, exp(-i omega t), outgoing exp(ikr)/r in nm.
    Positions (site,3) are real. Complex moments (site,3) can have leading
    batch dimensions. Normalization as in cylindrical_recoil.amplitudes.
    Inspect both angular quadrature and truncation before using the result.
    """
    if (not all(type(v) is int for v in (order, polar, azimuth))
            or not (1 <= order < polar and azimuth > 2*order)
            or not 0 < wavelength_nm < np.inf or np.iscomplexobj(points_nm)):
        raise ValueError("need positive wavelength, resolved grid and real positions")
    r = np.asarray(points_nm, float)
    p = np.asarray(moments_nm3, complex)
    if (r.ndim != 2 or r.shape[1] != 3 or not len(r) or p.shape[-2:] != r.shape
            or not p.size or not np.isfinite(r).all() or not np.isfinite(p).all()):
        raise ValueError("need matching finite arrays of dipole triples")
    rays, weights, l, m, _, _, basis, phi = _angular(order, polar, azimuth)
    east = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
    south = np.cross(east, rays)
    k = 2*np.pi/wavelength_nm
    # Transverse components of (I - n nᵀ)p equal those of p.
    wave = np.exp(-1j*k*(rays@r.T))
    field = (wave@p)*k**2
    tangent = np.concatenate([(field*direction).sum(axis=-1)*weights
                              for direction in (south, east)], axis=-1)
    u, v = np.split(tangent@basis.conj().T, 2, axis=-1)
    if not np.isfinite([u, v]).all():
        raise ArithmeticError("nonfinite multipoles")
    return dict(l=l, m=m, U_nm=u, V_nm=v)
