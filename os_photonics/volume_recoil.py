"""Direct vacuum momentum integrals of volume polarization in a standing drive."""
import numpy as np


def integrate(*, points_nm, polarization_nm3, wavelength_nm, irradiance_W_m2,
              counter, spin, polar, azimuth):
    """Use (epsilon_r-1) E dV, with unit +z incident field (x+i spin y)/sqrt(2)."""
    r, p = np.asarray(points_nm, float), np.asarray(polarization_nm3, complex)
    if (r.ndim != 2 or r.shape != p.shape or not len(r) or r.shape[1] != 3
            or not np.isfinite(r).all() or not np.isfinite(p).all()
            or not 0 < wavelength_nm < np.inf or not 0 < irradiance_W_m2 < np.inf
            or spin not in (-1, 1) or not np.isfinite(counter)
            or type(polar) is not int or not 2 <= polar <= 128
            or type(azimuth) is not int or not 3 <= azimuth <= 257 or not azimuth % 2):
        raise ValueError("expected finite vector samples, vacuum drive and odd azimuth count")
    k = 2*np.pi/wavelength_nm
    scale = irradiance_W_m2*1e-18
    axes = np.eye(3)
    pol = (axes[0]+1j*spin*axes[1])/np.sqrt(2)
    ext, momentum, angular = 0., np.zeros(3), np.zeros(3)
    for direction, amplitude in ((axes[2], 1), (-axes[2], counter)):
        wave = amplitude*np.exp(1j*k*(r@direction))
        dot = wave.conj()*(p@pol.conj())
        removed = scale*k*dot.sum().imag
        ext += removed
        momentum += removed*direction
        orbital = k*(dot@np.cross(r, direction))
        rotation = np.cross(pol.conj(), wave.conj()@p)
        angular += scale*k*(orbital-1j*rotation).imag

    mu, weights = np.polynomial.legendre.leggauss(polar)
    phi = 2*np.pi*np.arange(azimuth)/azimuth
    east = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=1)
    modes = np.arange(-(azimuth//2), azimuth//2+1)
    power = np.zeros(azimuth)
    # The derivative of the phase requires only three spatial first moments.
    columns = np.hstack([p, (r[:, :, None]*p[:, None, :]).reshape(len(p), 9)])
    for u, weight in zip(mu, weights):
        rays = np.sqrt(1-u*u)*np.cross(east, axes[2])+u*axes[2]
        raw = k**2/(4*np.pi)*(np.exp(-1j*k*(rays@r.T))@columns)
        dipole = raw[:, :3]
        field = dipole-rays*np.sum(rays*dipole, axis=1)[:, None]
        tangential = np.stack([np.sum(field*v, axis=1) for v in (np.cross(east, rays), east)], axis=1)
        coeff = np.fft.fft(tangential, axis=0)[modes]/azimuth
        factor = scale*2*np.pi*weight
        power += factor*np.sum(abs(coeff)**2, axis=1)
        momentum -= factor/azimuth*(np.sum(abs(field)**2, axis=1)@rays)
        # Total rotations commute with transverse projection. Contract
        # with the already transverse field to drop the second projector.
        moment = np.einsum("ijk,ik->ij", raw[:, 3:].reshape(-1, 3, 3), field.conj())
        carried = k*np.cross(moment, rays)+1j*np.cross(dipole, field.conj())
        angular -= factor*carried.real.mean(axis=0)
    force = momentum/299792458
    torque = angular/(299792458*k*1e9)
    if not np.isfinite(np.r_[force, torque, ext, power]).all():
        raise ArithmeticError("unresolved radiation integral")
    return dict(force_N=force, torque_vector_Nm=torque, net_W=ext-power.sum(),
                axial_N=force[2], torque_Nm=torque[2], power_W=power, m=modes,
                modal_torque_Nm=(spin*ext-modes@power)/(299792458*k*1e9))
