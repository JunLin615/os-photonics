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


def first_moment(m, mu, weights, left, right):
    """Integrate n Re(left* · right) over the sphere in nm².

    Use common integer orders m, outgoing polar cosines mu, weights
    including 2π, and two (nodes, orders, 2) tangent amplitudes in nm.
    The result is in the frame defining the common azimuthal origin.
    """
    modes = np.asarray(m)
    u = np.asarray(mu, dtype=float)
    w = np.asarray(weights, dtype=float)
    a, b = np.asarray(left, complex), np.asarray(right, complex)
    if (modes.ndim != 1 or modes.dtype.kind not in "iu" or not len(modes)
            or len(np.unique(modes)) != len(modes) or u.ndim != 1 or not len(u)
            or w.shape != u.shape or not np.all(abs(u) <= 1) or not np.all(w > 0)
            or a.shape != (len(u), len(modes), 2) or b.shape != a.shape
            or not all(np.isfinite(v).all() for v in (w, a, b))):
        raise ValueError("expected distinct integer modes, polar quadrature and tangent fields")
    z = (w*u)@np.sum((a.conj()*b).real, axis=(1, 2))
    # x+i y introduces exp(+iφ), coupling the left mode to its predecessor.
    index = {int(value): i for i, value in enumerate(modes)}
    hi = [index[t] for t in index if t-1 in index]
    lo = [index[t-1] for t in index if t-1 in index]
    overlap = (a[:, hi].conj()*b[:, lo]+b[:, hi].conj()*a[:, lo])/2
    xy = (w*np.sqrt(1-u*u))@overlap.sum(axis=(1, 2))
    return np.array([xy.real, xy.imag, z])


def circular_flux(*, moments, wavelength_nm, direction, transverse, spin, counter,
                  irradiance_W_m2, nodes, cutoff):
    """Axial vacuum flux for prescribed moments under a circular standing drive.

    Both waves use (transverse + i spin direction × transverse)/sqrt(2).
    counter is the complex reverse amplitude at the origin. Irradiance is
    forward only. Net inward watts may differ from local heating.
    """
    z, x = _unit(direction), _unit(transverse)
    if (abs(z@x) > 1e-12 or spin not in (-1, 1) or not np.isfinite(counter)
            or not isfinite(irradiance_W_m2) or irradiance_W_m2 <= 0):
        raise ValueError("expected orthogonal axes, unit spin, finite counter and positive irradiance")
    m, mu, w, field = amplitudes(moments=moments, wavelength_nm=wavelength_nm,
                                 direction=z, nodes=nodes, cutoff=cutoff)
    k = 2*pi/wavelength_nm
    factor = irradiance_W_m2*1e-18
    light = 299792458
    r = np.asarray([s["center_nm"] for s in moments])
    p = _complex([s["moment_nm3"] for s in moments])
    jones = (x+1j*spin*np.cross(z, x))/np.sqrt(2)
    phase = np.exp(1j*k*(r@z))
    incident = np.stack((phase, counter*phase.conj()))
    ext = 4*pi*k*factor*(incident.conj()@(p@jones.conj())).imag
    angular = factor*np.sum(abs(field)**2, axis=2)
    power = w@angular
    first = (w*mu)@angular.sum(axis=1)
    omega = k*1e9*light
    values = [ext.sum()-power.sum(), (ext[0]-ext[1]-first)/light,
              (spin*ext.sum()-m@power)/omega, power[m != spin].sum()]
    if not np.isfinite(values).all():
        raise ArithmeticError("nonfinite circular flux")
    return dict(zip(("net_W", "axial_N", "torque_Nm", "other_W"), map(float, values)),
                m=m.tolist(), power_W=power.tolist())


def jones_flux(*, moments, wavelength_nm, direction, transverse, forward, reverse,
               irradiance_W_m2, nodes, cutoff):
    """Axial flux for two arbitrary xy Jones vectors, in the same lab frame.

    Fields refer to the origin and unit squared norm gives irradiance_W_m2.
    Moments must already include both incident waves coherently.
    """
    z, x = _unit(direction), _unit(transverse)
    fields = np.asarray([forward, reverse], complex)
    if (abs(z@x) > 1e-12 or fields.shape != (2, 2) or not np.isfinite(fields).all()
            or not 0 < irradiance_W_m2 < np.inf):
        raise ValueError("expected orthogonal axes, finite xy fields and positive irradiance")
    m, mu, w, field = amplitudes(moments=moments, wavelength_nm=wavelength_nm,
                                 direction=z, nodes=nodes, cutoff=cutoff)
    k = 2*pi/wavelength_nm
    scale = irradiance_W_m2*1e-18
    points = np.asarray([s["center_nm"] for s in moments], float)
    p = _complex([s["moment_nm3"] for s in moments])
    y = np.cross(z, x)
    wave = np.exp(1j*k*(points@z))
    projections = np.stack([wave.conj(), wave])@p
    # z angular momentum of each plane wave acts on the lab polarization.
    incident = fields@np.stack([x, y])
    angular = 1j*np.cross(z, incident)

    def extinct(v):
        return 4*pi*k*scale*np.sum(projections*v.conj(), axis=1).imag

    ext = extinct(incident)
    density = scale*np.sum(abs(field)**2, axis=2)
    power = w@density
    first = (w*mu)@density.sum(axis=1)
    omega = k*1e9*299792458
    values = [(ext[0]-ext[1]-first)/299792458, (extinct(angular).sum()-m@power)/omega,
              ext.sum()-power.sum(), power[abs(m) != 1].sum()]
    if not np.isfinite(values).all():
        raise ArithmeticError("nonfinite Jones flux")
    return dict(zip(("axial_N", "torque_Nm", "net_W", "other_W"), map(float, values)),
                m=m.tolist(), power_W=power.tolist())


def winding_increment(*, difference_moments, wavelength_nm, direction, irradiance_W_m2,
                      nodes, cutoff, winding, first_only=False, paired=False):
    """Conditional axial transfer increment for one or two signed angular harmonics.

    Use an axisymmetric baseline plus index perturbations proportional to
    exp(i*winding*phi) and convergent outgoing contrast series. Supply
    complex perturbed-minus-baseline dipoles on identical sites. Both
    incident plane waves must be axial. With paired=True include both
    signed sidebands and supply the m=±1 response separately, including
    any angular return paths. Does not infer the background.
    """
    if (type(winding) is not int or abs(winding) < 3 or type(first_only) is not bool
            or type(paired) is not bool
            or type(cutoff) is not int or cutoff <= abs(winding)
            or not 0 < irradiance_W_m2 < np.inf):
        raise ValueError("expected resolved |winding| >= 3 and positive irradiance")
    m, mu, w, field = amplitudes(moments=difference_moments, wavelength_nm=wavelength_nm,
                                 direction=direction, nodes=nodes, cutoff=cutoff)
    order = np.arange(1, 2 if first_only else 1+(cutoff+1)//abs(winding))
    if paired:
        order = np.r_[order, -order]
    keep = np.isin(m, (order[:, None]*winding+np.array([-1, 1])).ravel())
    density = irradiance_W_m2*1e-18*np.sum(abs(field)**2, axis=2)
    raw = w@density
    power = np.where(keep, raw, 0)
    first = (w*mu)@density[:, keep].sum(axis=1)
    omega = 2*pi*1e9*299792458/wavelength_nm
    values = [-first/299792458, -(m@power)/omega, -power.sum(), power.sum()]
    if not np.isfinite(values).all() or not np.isfinite(raw).all():
        raise ArithmeticError("nonfinite winding transfer")
    return dict(zip(("axial_N", "torque_Nm", "net_W", "other_W"), map(float, values)),
                m=m.tolist(), power_W=power.tolist(), omitted_W=float(raw[~keep].sum()))


def axial_tail(*, points_nm, forward_nm3, reverse_nm3, wavelength_nm,
               direction, irradiance_W_m2, cutoff):
    """Absolute bounds for |m| > cutoff for axial plane-wave illumination.

    Give Cartesian complex dipoles for each arm separately. Covers every
    relative phase and any subset of the tail, in exact arithmetic. Does
    not include errors in the supplied moments or floating-point error.
    """
    from math import factorial

    z = _unit(direction)
    z = z/np.linalg.norm(z)
    p = np.asarray(points_nm, float)
    a, b = np.asarray(forward_nm3, complex), np.asarray(reverse_nm3, complex)
    if (type(cutoff) is not int or not 1 <= cutoff <= 128
            or not 0 < wavelength_nm < np.inf or not 0 < irradiance_W_m2 < np.inf
            or p.ndim != 2 or not len(p) or p.shape[1] != 3
            or p.shape != a.shape or p.shape != b.shape
            or not all(np.isfinite(v).all() for v in (p, a, b))):
        raise ValueError("expected two finite moment arrays on identical sites")
    k = 2*pi/wavelength_nm
    radius = np.hypot.reduce(np.cross(p, z), axis=1).max()
    q = k*radius/2
    ratio = q/(cutoff+1)
    if not ratio < 1:
        raise ValueError("increase cutoff until the Bessel bound decreases")
    # The orthonormal tangent projection has only harmonics 0, ±1.
    # Each coefficient has operator norm <= 1. For |m| >= cutoff+1
    # bound its three neighbors by q**j/j!, starting at j=|m|-1.
    weight = (np.hypot.reduce(abs(a), axis=1)+np.hypot.reduce(abs(b), axis=1)).sum()
    amplitude = k*k*weight*(1+ratio+ratio**2)*q**cutoff/float(factorial(cutoff))
    # Integrate over 4 pi, sum both tails and their first angular moment.
    r = ratio**2
    power = 8*pi*irradiance_W_m2*1e-18*amplitude**2/(1-r)
    c = 299792458
    torque = power*(cutoff+1+r/(1-r))/(c*k*1e9)
    if (not np.isfinite([power, torque]).all() or
            (radius > 0 and weight > 0 and min(power/c, torque) == 0)):
        raise ArithmeticError("unresolved tail estimate")
    return dict(axial_N=float(power/c), torque_Nm=float(torque),
                net_W=float(power), other_W=float(power))
