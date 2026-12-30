"""Vector spherical harmonics for weakly inhomogeneous dielectric shells.

Optional NumPy and SciPy >=1.15. Vacuum, exp(-i omega t), no permeability
contrast. Lengths in nm. The inner sphere occupies half the outer radius.
"""
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, legint, legval
from .shell_beams import incident as plane_fields
from scipy.interpolate import BarycentricInterpolator
from scipy.special import sph_harm_y, spherical_jn, spherical_yn


def _angular(order, polar, azimuth):
    mu, w = leggauss(polar)
    phi = 2*pi*np.arange(azimuth)/azimuth
    u, a = (v.ravel() for v in np.meshgrid(mu, phi, indexing="ij"))
    weights = np.repeat(w, azimuth)*2*pi/azimuth
    s = np.sqrt(1-u*u)
    rays = np.column_stack([s*np.cos(a), s*np.sin(a), u])
    l, m = np.array([(n, j) for n in range(1, order+1) for j in range(-n, n+1)]).T
    y, grad = sph_harm_y(l[:, None], m[:, None], np.arccos(u), a, diff_n=1)
    root = np.sqrt(l*(l+1))
    theta, phi = grad[..., 0]/root[:, None], grad[..., 1]/(root[:, None]*s)
    # Tangential basis U = angular gradient / sqrt(l(l+1)), V = r cross U.
    tangent = np.block([[theta, phi], [-phi, theta]])
    return rays, weights, l, m, root, y, tangent, a


def _regular(l, t, n):
    z = n*t
    j = spherical_jn(l, z)
    return t*j, j+z*spherical_jn(l, z, True)


def _propagator(degree, t, Q, end, inner, outer, n):
    """Map stage sources and outgoing-boundary data to stages and endpoints."""
    # Unknowns are initial state and all Gauss-stage derivatives, not
    # coefficients of growing and decaying solutions at the outer radius.
    size = len(t)
    eye = np.eye(4)
    sample = np.kron(np.column_stack([np.ones(size), Q]), eye)
    start = np.zeros((4, 4*(size+1)))
    start[:, :4] = eye
    stop = np.kron(np.r_[1., end], eye)
    A = np.zeros((size, 4, 4), complex)
    ratio = degree*(degree+1)/t**2
    eps = n*n
    # State is t times (E_U,E_V,H_U,H_V), H in vacuum impedance units.
    A[:, 0, 3] = 1j*(1-ratio/eps)
    A[:, 1, 2] = -1j
    A[:, 2, 1] = 1j*(ratio-eps)
    A[:, 3, 0] = 1j*eps
    matrix = -(A@sample.reshape(size, 4, -1)).reshape(4*size, -1)
    matrix[:, 4:] += np.eye(4*size)
    f, df = _regular(degree, inner, n)
    j, dj = _regular(degree, outer, 1.)
    y = spherical_yn(degree, outer)
    h = j+1j*outer*y
    dh = dj+1j*(y+outer*spherical_yn(degree, outer, True))

    def boundary(log_derivative, perm):
        return np.array([[1, 0, 0, 1j*log_derivative/perm],
                         [0, -1j*log_derivative, 1, 0]])

    out = boundary(dh/h, 1.)
    matrix = np.vstack([matrix, boundary(df/f, eps)@start, out@stop])
    evaluate = np.vstack([sample, start, stop])
    return evaluate@np.linalg.inv(matrix), out, (-1j)**(degree+1)/h


def solve(*, wavelength_nm, radius_nm, core, shell_index, counter=None, spin=None, waves=None,
          irradiance_W_m2, order, radial, polar, azimuth, tolerance=1e-12,
          max_iterations=30, samples=False, probes_nm=None, expansion=None):
    """Solve a scalar-index shell under a common circular Jones pair.

    shell_index receives (radial, polar*azimuth, 3) coordinates divided by
    radius and must return one complex index per point. The returned complex
    far field in nm is in the local theta,phi basis at polar Gauss nodes and
    equidistant azimuths from zero. Inspect refinement separately.
    expansion selects a finite index-contrast series for the tangential
    state. Radial E uses the actual permittivity at that approximate state.
    This bypasses iteration. No convergence or accuracy is implied.
    """
    if waves is not None:
        if counter is not None or spin is not None or len(waves) != 2:
            raise ValueError("choose a circular pair or general plane waves")
        counter, spin = 0j, 1
    if spin is None or counter is None:
        raise ValueError("specify spin and counter for circular illumination")
    if type(samples) is not bool:
        raise ValueError("samples must be boolean")
    if (not all(np.isfinite(v) for v in (wavelength_nm, radius_nm, core, counter,
                                        irradiance_W_m2, tolerance))
            or min(wavelength_nm, radius_nm, irradiance_W_m2, tolerance) <= 0
            or core.real <= 0 or core.imag < 0 or spin not in (-1, 1)
            or not all(type(v) is int for v in (order, radial, polar, azimuth, max_iterations))
            or not (1 <= order <= 24 and radial >= 2 and polar > order
                    and azimuth > 2*order and max_iterations >= 1)):
        raise ValueError("expected passive core, circular drive and resolved angular grid")
    k = 2*pi/wavelength_nm
    outer = k*radius_nm
    inner = outer/2
    rays, w, l, m, root, Y, T, phi = _angular(order, polar, azimuth)
    u = rays[:, 2]
    w2 = np.tile(w, 2)
    z, b = leggauss(radial)
    t = inner*(3+z)/2
    # Integrate cardinal polynomials through each Gauss node.
    V = legvander(z, radial-1)
    primitive = legint(np.linalg.inv(V), lbnd=-1)
    Q = legval(z, primitive).T*inner/2
    end = b*inner/2
    n = np.asarray(shell_index(t[:, None, None]*rays/outer), complex)
    if (n.shape != (radial, len(w)) or not np.isfinite(n).all()
            or np.any(n.real <= 0) or np.any(n.imag < 0)):
        raise ValueError("expected one passive positive index per shell node")
    eps = n*n
    contrast = np.tile(eps-core**2, (1, 2))
    inverse = 1/eps-1/core**2
    project_t = (T.conj()*w2).T
    project_r = (Y.conj()*w).T

    def incident(sign):
        e = outer*np.exp(1j*(sign*outer*u+spin*phi))/np.sqrt(2)
        tang = np.r_[e*u, e*1j*spin]@project_t
        return np.column_stack(np.split(tang, 2)+np.split(-1j*spin*sign*tang, 2))

    if waves is None:
        plus, minus = incident(1), counter*incident(-1)
        drive = plus+minus
        weighted = [np.zeros_like(drive), np.zeros_like(drive), plus-minus]
    else:
        east = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
        south = np.cross(east, rays)

        def project(fields):
            tang = np.hstack([np.sum(fields*v, axis=2) for v in (south, east)])
            return np.split((outer*tang)@project_t, 2, axis=1)

        E, H = plane_fields(waves, outer*rays, moments=True)
        drive, *weighted = np.stack(project(E)+project(H), axis=2)
    rhs = np.zeros((len(l), 4*(radial+1)), complex)
    maps = []
    far = np.empty(len(l), complex)
    for degree in range(1, order+1):
        idx = slice(degree**2-1, (degree+1)**2-1)
        matrix, boundary, factor = _propagator(degree, t, Q, end, inner, outer, core)
        maps.append((idx, matrix))
        far[idx] = factor/k
        rhs[idx, -2:] = drive[idx]@boundary.T

    def propagate():
        out = np.empty((len(l), 4*(radial+2)), complex)
        for idx, matrix in maps:
            out[idx] = rhs[idx]@matrix.T
        return out.reshape(len(l), radial+2, 4).transpose(1, 2, 0)

    state = propagate()

    def forcing(previous, tangential, reciprocal):
        eu, ev, _, hv = previous[:radial].transpose(1, 0, 2)
        change = (np.column_stack([eu, ev])@T*tangential)@project_t
        du, dv = np.split(change, 2, axis=1)
        dr = (((hv*root)@Y*reciprocal)@project_r)*root/t[:, None]**2
        source = np.stack([-1j*dr, np.zeros_like(dr), -1j*dv, 1j*du], axis=-1)
        return source.transpose(1, 0, 2).reshape(len(l), -1)

    if expansion is None:
        for iteration in range(1, max_iterations+1):
            rhs[:, :4*radial] = forcing(state, contrast, inverse)
            updated = propagate()
            size = np.linalg.norm(updated)
            diff = np.linalg.norm(updated-state)/(size if size else 1.)
            state = updated
            if diff <= tolerance:
                break
        else:
            raise ArithmeticError("shell iteration did not converge")
    else:
        # Formal parameter s in n = core + s*(n-core). Only the
        # zeroth field has incident boundary data. Convolve all lower
        # fields with coefficients of epsilon and its reciprocal.
        if type(expansion) is not int or not 1 <= expansion <= 8:
            raise ValueError("expected expansion order 1 to 8")
        ratio = (n-core)/core
        if np.any(abs(ratio) >= 1):
            raise ValueError("reciprocal series outside unit disk")
        rhs[:, -2:] = 0
        terms = [state]
        for degree in range(1, expansion+1):
            rhs[:, :4*radial] = 0
            for j in range(1, degree+1):
                perm = (2 if j == 1 else 1)*core**2*ratio**j
                tangential = np.tile(perm, (1, 2)) if j <= 2 else 0
                reciprocal = (j+1)*(-ratio)**j/core**2
                rhs[:, :4*radial] += forcing(terms[degree-j], tangential, reciprocal)
            terms.append(propagate())
        state = sum(terms)
        iteration = 0
        diff = None

    eu, ev, _, hv = state[:radial].transpose(1, 0, 2)
    et = np.column_stack([eu, ev])@T
    er = -1j*((hv*root)@Y)/(t[:, None]*eps)
    shell_heat = end@(np.tile(eps.imag, (1, 2))*abs(et)**2@w2+eps.imag*abs(er)**2@w)
    # Integrate core loss independently using regular Riccati-Bessel waves.
    tc = inner*(1+z[:, None])/2
    f, df = _regular(l, tc, core)
    factor = _regular(l, inner, core)[0]
    e, h = state[-2, [1, 3]]/factor
    density = abs(f*e)**2+(abs(df*h)**2+abs(root*f*h/tc)**2)/abs(core)**4
    core_heat = (core**2).imag*(end@density.sum(axis=1))
    scattered = state[-1].T-drive

    result = _flux(scattered, drive, weighted, far, rays, w, l, m, T, polar, azimuth,
                   radius_nm, wavelength_nm, counter, spin, irradiance_W_m2, waves)
    scale = irradiance_W_m2*1e-18
    heat = scale*(core_heat+shell_heat)/k**2
    if not np.isfinite(heat):
        raise ArithmeticError("nonfinite shell absorption")
    result.update(heat_W=heat, iterations=iteration, relative_change=diff)
    if expansion is not None:
        result["expansion"] = expansion
        if waves is None:
            boundaries = np.stack([v[-1].T for v in terms])
            boundaries[0] -= drive
            result["series"] = dict(boundaries=boundaries, drive=drive, weighted=weighted,
                                    far=far, order=order, polar=polar, azimuth=azimuth,
                                    radius_nm=radius_nm, wavelength_nm=wavelength_nm,
                                    counter=counter, spin=spin, irradiance_W_m2=irradiance_W_m2)
        result["last_term_relative"] = float(np.linalg.norm(terms[-1]) /
                                              (np.linalg.norm(state) or 1.))
        for key, component in (("U_terms_nm", 3), ("V_terms_nm", 1)):
            amplitudes = np.stack([v[-1, component] for v in terms])
            amplitudes[0] -= drive[:, component]
            result[key] = amplitudes*far
    if probes_nm is not None:
        result["electric"] = _probe(probes_nm, k, inner, outer, core, shell_index,
                                    l, m, root, e, h, t, state)
        if expansion is not None:
            # First evaluate D_r/core² and E_t order by order. Only D_r
            # needs convolution with (1+s*(n-core)/core)^(-2).
            points = np.asarray(probes_nm, float)
            r = np.linalg.norm(points, axis=1)
            normal = points/np.where(r > 0, r, 1.)[:, None]
            shell = r*k > inner*(1+1e-14)
            change = np.zeros(len(points), complex)
            if shell.any():
                local = np.asarray(shell_index(points[None, shell]*k/outer), complex)
                change[shell] = (core-local[0])/core
                if np.any(abs(change) >= 1):
                    raise ValueError("reciprocal series outside unit disk at probes")

            def uniform(q):
                return np.full(q.shape[:-1], core)

            radial_terms = []
            fields = []
            for degree, term in enumerate(terms):
                a, b = term[-2, [1, 3]]/factor
                field = _probe(points, k, inner, outer, core, uniform,
                               l, m, root, a, b, t, term)
                radial_terms.append(np.sum(field*normal, axis=1))
                for j in range(1, degree+1):
                    field += normal*((j+1)*change**j*radial_terms[degree-j])[:, None]
                fields.append(field)
            result["electric_terms"] = np.stack(fields)
            if not np.isfinite(result["electric_terms"]).all():
                raise ArithmeticError("nonfinite probe expansion")
    if samples:
        # Regular core coefficients, then concatenate core and shell in
        # increasing radius. The stored solver fields include a factor t.
        cr = -1j*((f*h*root)@Y)/(tc*core**2)
        ct = np.column_stack([-1j*df*h/core**2, f*e])@T
        radius = np.r_[tc[:, 0], t]
        tangential = np.vstack([ct, et])/radius[:, None]
        radial_field = np.vstack([cr, er])/radius[:, None]
        meridian, az = np.split(tangential, 2, axis=1)
        east = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
        cartesian = (radial_field[..., None]*rays+meridian[..., None]*np.cross(east, rays)
                     +az[..., None]*east)
        position = radius[:, None, None]*rays/k
        volume = np.outer(np.tile(end, 2)*radius**2, w)/k**3
        loss = np.vstack([np.full_like(eps.real, (core**2).imag), eps.imag])
        density = scale*k*loss*np.sum(abs(cartesian)**2, axis=2)
        if not all(np.isfinite(v).all() for v in (position, volume, cartesian, density)):
            raise ArithmeticError("nonfinite interior samples")
        result["samples"] = dict(points_nm=position.reshape(-1, 3), weights_nm3=volume.ravel(),
                                 electric=cartesian.reshape(-1, 3), density_W_nm3=density.ravel())
    return result


def surface_stress(*, radiation, surface_nm, polar, azimuth, energy=False):
    """Integrate vacuum tractions independently on a concentric sphere."""
    order = radiation["order"]
    if (not np.isfinite(surface_nm) or surface_nm <= radiation["radius_nm"]
            or type(polar) is not int or type(azimuth) is not int
            or polar <= order or azimuth <= 2*order):
        raise ValueError("expected enclosing radius and resolved angular grid")
    rays, w, l, _, root, Y, T, phi = _angular(order, polar, azimuth)
    k = 2*pi/radiation["wavelength_nm"]
    q = k*surface_nm
    z = radiation["counter"]
    spin = radiation["spin"]
    a = radiation["U_nm"]*k/(-1j)**(l+1)
    b = radiation["V_nm"]*k/(-1j)**(l+1)
    h = spherical_jn(l, q)+1j*spherical_yn(l, q)
    dh = h/q+spherical_jn(l, q, True)+1j*spherical_yn(l, q, True)
    east = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
    south = np.cross(east, rays)

    def outgoing(u, v):
        er = (-1j*root*u*h/q)@Y
        et, ep = np.split(np.r_[-1j*u*dh, v*h]@T, 2)
        return er[:, None]*rays+et[:, None]*south+ep[:, None]*east

    wave = np.exp(1j*q*rays[:, 2])[:, None]
    pol = np.array([1, 1j*spin, 0])/np.sqrt(2)
    E = (wave+z*wave.conj())*pol
    H = -1j*spin*(wave-z*wave.conj())*pol

    if radiation.get("waves") is not None:
        E, H = plane_fields(radiation["waves"], q*rays)

    def traction(f):
        return (f*np.sum(f.conj()*rays, axis=1)[:, None]).real-.5*rays*np.sum(
            abs(f)**2, axis=1)[:, None]

    total_e, total_h = E+outgoing(a, b), H+outgoing(-b, a)
    loads = traction(total_e)+traction(total_h)-traction(E)-traction(H)
    factor = radiation["irradiance_W_m2"]*(surface_nm*1e-9)**2/299792458
    force = factor*(w@loads)
    torque = factor*surface_nm*1e-9*(w@np.cross(rays, loads))
    if not np.isfinite(force).all() or not np.isfinite(torque).all():
        raise ArithmeticError("nonfinite stress")
    result = dict(force_N=force, torque_vector_Nm=torque)
    if energy:
        flow = np.cross(total_e, total_h.conj())-np.cross(E, H.conj())
        result["net_W"] = -factor*299792458*(w@np.sum(flow.real*rays, axis=1))
        if not np.isfinite(result["net_W"]):
            raise ArithmeticError("nonfinite inward flux")
    return result


def _probe(points, k, inner, outer, core, shell_index, l, m, root, e, h, t, state):
    """Evaluate regular core waves or collocated shell polynomial at probe points."""
    points = np.asarray(points, float)
    if (points.ndim != 2 or not len(points) or points.shape[1] != 3
            or not np.isfinite(points).all()):
        raise ValueError("expected finite Cartesian interior probes")
    q = np.linalg.norm(points, axis=1)*k
    if np.any(q > outer*(1+1e-14)):
        raise ValueError("probe outside sphere")
    # N Gauss derivatives give a degree-N state polynomial. Include the
    # initial state at the core boundary to fix the integration constant.
    nodes = np.r_[inner, t]
    gaps = nodes[:, None]-nodes[None, :]
    weights = 1/np.prod(gaps+np.eye(len(nodes)), axis=1)
    interpolate = BarycentricInterpolator(nodes, np.concatenate([state[-2:-1], state[:-2]]),
                                         axis=0, wi=weights)
    result = np.empty_like(points, complex)
    for start in range(0, len(q), 512):
        sl = slice(start, start+512)
        x, y, z = points[sl].T
        radius = q[sl]
        phi = np.arctan2(y, x)
        theta = np.arctan2(np.hypot(x, y), z)
        theta[radius == 0] = 0
        Y, grad = sph_harm_y(l, m, theta[:, None], phi[:, None], diff_n=1)
        s, c = np.sin(theta), np.cos(theta)
        meridian = grad[..., 0]/root
        pole = (x == 0) & (y == 0)
        s[pole] = 0
        az = grad[..., 1]/(root*np.where(pole, 1., s)[:, None])
        # At a pole only |m|=1 contributes. Take the theta derivative
        # of numerator and denominator of i m Y / sin(theta).
        az[pole] = 1j*m*meridian[pole]/c[pole, None]
        er, eu, ev = (np.empty(len(x), complex) for _ in range(3))
        inside = radius <= inner*(1+1e-14)
        for mask in (inside, ~inside):
            if not mask.any():
                continue
            tau = radius[mask, None]
            if mask is inside:
                f, df = _regular(l, tau, core)
                ratio = np.divide(f, tau*tau, out=np.zeros_like(f), where=tau != 0)
                tangent = np.divide(df, tau, out=np.zeros_like(df), where=tau != 0)
                ratio[tau[:, 0] == 0] = np.where(l == 1, core/3, 0)
                tangent[tau[:, 0] == 0] = np.where(l == 1, 2*core/3, 0)
                a, b = -1j*tangent*h/core**2, ratio*tau*e
                d = -1j*root*ratio*h/core**2
            else:
                n = np.asarray(shell_index(points[sl][mask][None, :, :]*k/outer), complex)
                if (n.shape != (1, len(tau)) or not np.isfinite(n).all()
                        or np.any(n.real <= 0) or np.any(n.imag < 0)):
                    raise ValueError("expected passive index at probes")
                U, V, _, H = interpolate(tau[:, 0]).transpose(1, 0, 2)
                a, b = U/tau, V/tau
                d = -1j*root*H/(n.T*tau)**2
            er[mask] = np.sum(d*Y[mask], axis=1)
            eu[mask] = np.sum(a*meridian[mask]-b*az[mask], axis=1)
            ev[mask] = np.sum(a*az[mask]+b*meridian[mask], axis=1)
        horizontal = s*er+c*eu
        result[sl] = np.column_stack([horizontal*np.cos(phi)-ev*np.sin(phi),
                                      horizontal*np.sin(phi)+ev*np.cos(phi), c*er-s*eu])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite electric probes")
    return result


def _flux(scattered, drive, weighted, far, rays, w, l, m, T, polar, azimuth,
          radius_nm, wavelength_nm, counter, spin, irradiance_W_m2, waves):
    """Exterior transfer for a specified incident and outgoing boundary state."""
    k = 2*pi/wavelength_nm
    order = int(l[-1])

    def cross(a, b):
        return np.sum(a[:, 0]*b[:, 3].conj()-a[:, 1]*b[:, 2].conj()).real

    scale = irradiance_W_m2*1e-18
    def extinct(a):
        return -scale/k**2*(cross(a, scattered)+cross(scattered, a))

    extinction = extinct(drive)
    removed = np.array([extinct(v) for v in weighted])
    # Outgoing H_V tends to E_U. Both V components use t h_l^(1)(t).
    a, b = scattered[:, 3]*far, scattered[:, 1]*far
    F = np.column_stack(np.split(np.r_[a, b]@T, 2))
    first = scale*((w*np.sum(abs(F)**2, axis=1))@rays)
    orders = np.arange(-order, order+1)
    power = scale*np.bincount(m+order, weights=abs(a)**2+abs(b)**2, minlength=len(orders))
    force = (removed-first)/299792458
    net = extinction-power.sum()
    if not np.isfinite(net) or not np.isfinite(F).all():
        raise ArithmeticError("nonfinite shell solution")
    # The regular and outgoing U,V channels transform with the same
    # angular momentum matrices. Act on the scattered state before taking
    # the bilinear interference flux with the incident field.
    up, down = np.zeros_like(scattered), np.zeros_like(scattered)
    valid = m < l
    j = np.flatnonzero(valid)
    coeff = np.sqrt((l[j]-m[j])*(l[j]+m[j]+1))[:, None]
    up[j+1] = coeff*scattered[j]
    down[j] = coeff*scattered[j+1]

    def transfer(rotated):
        removed = -(cross(drive, rotated)+cross(rotated, drive))/k**2
        carried = np.vdot(a, rotated[:, 3]*far)+np.vdot(b, rotated[:, 1]*far)
        return scale*(removed-carried.real)/(299792458*k*1e9)

    torque = np.array([transfer((up+down)/2), transfer((up-down)/(2j)),
                       transfer(m[:, None]*scattered)])
    result = dict(axial_N=force[2], torque_Nm=torque[2], net_W=net,
                  m=orders, power_W=power, far_nm=F.reshape(polar, azimuth, 2))
    if not np.isfinite(torque).all() or not np.isfinite(force).all():
        raise ArithmeticError("nonfinite momentum")
    result.update(force_N=force, torque_vector_Nm=torque,
                  radiation=dict(order=order, radius_nm=radius_nm, wavelength_nm=wavelength_nm,
                                 counter=counter, spin=spin, irradiance_W_m2=irradiance_W_m2,
                                 waves=None if waves is None else tuple(np.copy(v) for v in waves),
                                 U_nm=a, V_nm=b))
    return result


def replay(*, series, scale, angle_deg):
    """Real contrast scaling and active +z rotation of a circular-pair series.

    Returns only exterior fluxes and fields. Validate the requested index
    profile, passivity and truncation accuracy separately before use.
    """
    if (not isinstance(series, dict) or "boundaries" not in series
            or any(isinstance(v, bool) or not np.isrealobj(v) or not np.isfinite(v)
                   for v in (scale, angle_deg))):
        raise ValueError("expected circular-pair series, real scale and angle")
    polar, azimuth = series["polar"], series["azimuth"]
    rays, w, l, m, _, _, T, _ = _angular(series["order"], polar, azimuth)
    # Each incident wave has total m=spin. Rotating the object alone
    # therefore multiplies outgoing channel m by exp[-i(m-spin) angle].
    phase = np.exp(-1j*(m-series["spin"])*np.deg2rad(angle_deg))
    scattered = np.polynomial.polynomial.polyval(float(scale), series["boundaries"])
    return _flux(scattered*phase[:, None], series["drive"], series["weighted"],
                 series["far"], rays, w, l, m, T, polar, azimuth, series["radius_nm"],
                 series["wavelength_nm"], series["counter"], series["spin"],
                 series["irradiance_W_m2"], None)
