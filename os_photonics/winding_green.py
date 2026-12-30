"""Single-winding dielectric perturbations by a uniform sphere Green function."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legint, legval, legvander
from scipy.special import sph_harm_y, spherical_jn, spherical_yn
from .graded_interior import electric


def _basis(l, m, mu):
    y, grad = sph_harm_y(l[:, None], m, np.arccos(mu), 0., diff_n=1)
    grad /= np.sqrt(l*(l+1))[:, None, None]
    grad[..., 1] /= np.sqrt(1-mu**2)
    return y, grad, grad[..., ::-1]*[-1, 1]


def _waves(l, t, n, magnetic):
    z = n*t[:, None]

    def pair(fn):
        v = fn(l, z)
        a = t[:, None]*v
        b = v+z*fn(l, z, True)
        # State (t E_V, t H_U) for TE or (t E_U, t H_V) for TM.
        return np.stack([a, 1j*b] if magnetic else [-1j*b/n**2, a], axis=-1)
    return pair(spherical_jn), pair(spherical_yn)


def _det(a, b):
    return a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]


def _response(l, t, n, magnetic, source, lower, upper, weights):
    left, irregular = _waves(l, t, n, magnetic)
    j, y = _waves(l, t[-1:], 1., magnetic)
    outside = (j+1j*y)[0]
    # Propagate a unit exterior outgoing wave inward through the sphere.
    a, b = left[-1], irregular[-1]
    right = (left*_det(outside, b)[:, None]+irregular*_det(a, outside)[:, None])/_det(a, b)[:, None]
    lft, rgt = left[:-1], right[:-1]
    det = _det(lft, rgt)
    inward = _det(source, rgt)/det
    regular = -upper@inward
    outgoing = _det(lft, source)/det
    state = lft*regular[..., None]+rgt*(lower@outgoing)[..., None]
    return state, (weights@outgoing)*(-1j)**(l+1), -weights@inward


def _setup(wavelength_nm, radius_nm, core, counter, spin, order, radial, polar, degrees, cosines):
    mu = np.asarray(cosines, float)
    if (type(spin) is not int or spin not in (-1, 1)
            or type(degrees) is not int
            or not 1 <= degrees <= 8 or type(order) is not int or not 1 <= order <= 19
            or any(type(a) is not int or not order+1 <= a <= 128 for a in (radial, polar))
            or mu.ndim != 1 or not len(mu) or not np.all(abs(mu) < 1)
            or not 0 < wavelength_nm < np.inf or not 0 < radius_nm < np.inf):
        raise ValueError("invalid signed mode, grid or geometry")
    k = 2*np.pi/wavelength_nm
    outer = radius_nm*k
    x, weights = leggauss(radial)
    t = (3+x)*outer/4
    weights *= outer/4
    primitive = legint(np.linalg.inv(legvander(x, radial-1)), lbnd=-1)
    lower = legval(x, primitive).T*outer/4
    upper = weights-lower
    u, w = leggauss(polar)
    w *= 2*np.pi
    s = np.sqrt(1-u*u)
    frame = np.stack([np.column_stack(v) for v in
                      ((s, 0*u, u), (u, 0*u, -s), (0*u, 1+0*u, 0*u))], axis=1)
    points = t[:, None, None]*frame[:, 0]/k
    e = electric(points_nm=points.reshape(-1, 3), radius_nm=radius_nm,
                 wavelength_nm=wavelength_nm, core=core, edge=core, counter=counter,
                 jones=np.array([1, spin*1j])/np.sqrt(2), order=order)
    incident = np.einsum("tuc,ubc->tub", e.reshape(points.shape), frame)

    def emit(m, p):
        l = np.arange(max(1, abs(m)), order+1)
        root = np.sqrt(l*(l+1))
        y, a, b = _basis(l, m, u)
        pr = (p[..., 0]*w)@y.conj().T
        pu, pv = [np.einsum("tuc,luc,u->tl", p[..., 1:], v.conj(), w)*t[:, None]
                  for v in (a, b)]
        args = np.r_[t, outer]
        tm, f, electric_core = _response(l, args, core, False, np.stack([-pr*root/core**2, 1j*pu], -1),
                          lower, upper, weights)
        te, g, magnetic_core = _response(l, args, core, True, np.stack([0*pv, -1j*pv], -1),
                          lower, upper, weights)
        # The local polarization term includes the longitudinal l=0 component.
        er = (-1j*((tm[..., 1]*root)@y)/t[:, None]**2-p[..., 0])/core**2
        et = (np.einsum("tl,luc->tuc", tm[..., 0], a)+
              np.einsum("tl,luc->tuc", te[..., 0], b))/t[:, None, None]
        _, grad, curl = _basis(l, m, mu)
        far = np.sum(f[:, None, None]*grad+g[:, None, None]*curl, axis=0)/k
        return np.concatenate([er[..., None], et], axis=-1), far, (electric_core, magnetic_core)

    return emit, incident, points, frame, t/outer, u


def solve(*, wavelength_nm, radius_nm, core, counter, spin, winding, delta_index,
          order, radial, polar, degrees, cosines, prescribed=None):
    """Return successive far-field terms in nm at phi=0, with signed mode indices.

    delta_index(r/R, cos(theta)) supplies the index step on the meridian.
    Multiply by exp(i winding phi) for the physical complex index perturbation.
    """
    if type(winding) is not int or not winding:
        raise ValueError("expected nonzero integer winding")
    emit, incident, points, frame, r, u = _setup(
        wavelength_nm, radius_nm, core, counter, spin, order, radial, polar, degrees, cosines)
    fields = [incident]
    modes = [spin+winding*i for i in range(1, degrees+1)]
    if max(map(abs, modes)) > order:
        raise ValueError("requested mode exceeds truncation")
    dn = np.asarray(delta_index(r[:, None], u[None, :]), complex)
    if (dn.shape != points.shape[:2] or not np.isfinite(dn).all()
            or np.any(abs(dn) > core.imag) or np.any(abs(dn) >= core.real)):
        raise ValueError("expected a passive signed perturbation on the full meridian grid")
    fixed = {} if prescribed is None else prescribed
    for k_order, values in fixed.items():
        if (type(k_order) is not int or not 1 <= k_order < degrees
                or np.shape(values) != points.shape or not np.isfinite(values).all()):
            raise ValueError("expected intermediate Cartesian fields on the same grid")
    far = []
    for i, m in enumerate(modes):
        p = (2*core*dn)[..., None]*fields[-1]
        if i:
            p += (dn*dn)[..., None]*fields[-2]
        response, outgoing, _ = emit(m, p)
        # A prescribed field replaces only the source for later orders.
        # Keep the outgoing coefficient computed from the current source.
        if i+1 in fixed:
            fields.append(np.einsum("tuc,ubc->tub", fixed[i+1], frame))
        else:
            fields.append(response)
        far.append(outgoing)
    if not np.isfinite(far).all() or not np.isfinite(fields).all():
        raise ArithmeticError("nonfinite Green response")
    return dict(modes=modes, prescribed=sorted(fixed), far_nm=np.stack(far), points_nm=points,
                electric_terms=np.einsum("itub,ubc->ituc", fields, frame))


def _product(left, right):
    """Sparse Fourier convolution of scalar and scalar or vector spectra."""
    result = {}
    for j, a in left.items():
        for m, b in right.items():
            result[j+m] = result.get(j+m, 0)+(a[..., None] if b.ndim == 3 else a)*b
    return result


def paths(*, spin, windings, degrees, targets=None):
    """Retain every prefix reaching a requested outgoing order by the degree limit."""
    steps = set(windings)
    if (type(spin) is not int or spin not in (-1, 1) or not steps
            or type(degrees) is not int or not 1 <= degrees <= 8
            or any(type(j) is not int or abs(j) > 32 for j in steps)):
        raise ValueError("invalid incident spin, winding or expansion degree")
    reachable = [{spin}]
    for _ in range(degrees):
        reachable.append({m+j for m in reachable[-1] for j in steps})
    if targets is not None:
        original = wanted = set(targets)
        if not wanted or any(type(m) is not int for m in wanted):
            raise ValueError("expected nonempty integer target orders")
        for i in range(degrees, 0, -1):
            reachable[i] &= wanted
            original = wanted = original | {m-j for m in reachable[i] for j in steps}
    return [sorted(row) for row in reachable]


def spectrum(*, wavelength_nm, radius_nm, core, counter, spin, harmonics,
             order, radial, polar, degrees, cosines, targets=None):
    """Return perturbation terms indexed by degree then signed azimuthal mode.

    harmonics maps signed integer winding to index change functions of
    normalized radius and polar cosine. A zero winding is allowed.
    """
    emit, incident, points, frame, r, u = _setup(
        wavelength_nm, radius_nm, core, counter, spin, order, radial, polar, degrees, cosines)
    requested = None if targets is None else set(targets)
    active = paths(spin=spin, windings=harmonics, degrees=degrees, targets=requested)
    if any(abs(m) > order for row in active for m in row):
        raise ValueError("all generated modes must fit the multipole truncation")
    dn = {j: np.asarray(fn(r[:, None], u[None, :]), complex) for j, fn in harmonics.items()}
    if any(v.shape != points.shape[:2] or not np.isfinite(v).all() for v in dn.values()):
        raise ValueError("expected finite meridian samples per harmonic")
    mean = core+dn.get(0, 0j)
    width = sum(abs(v) for j, v in dn.items() if j)
    if np.any(width > mean.imag) or np.any(width >= mean.real):
        raise ValueError("passivity not established by the harmonic triangle bound")
    square = _product(dn, dn)
    fields = [{spin: incident}]
    far, regular = [], []
    for i in range(degrees):
        sources = {m: 2*core*p for m, p in _product(dn, fields[-1]).items()}
        if i:
            for m, p in _product(square, fields[-2]).items():
                if m in active[i+1]:
                    sources[m] += p
        states, outgoing, inner = {}, {}, {}
        for m in active[i+1]:
            p = sources[m]
            states[m], outgoing[m], inner[m] = emit(m, p)
            if not (np.isfinite(states[m]).all() and np.isfinite(outgoing[m]).all()):
                raise ArithmeticError("nonfinite harmonic response")
        fields.append(states)
        regular.append(inner)
        far.append({m: f for m, f in outgoing.items() if requested is None or m in requested})
    return dict(far_terms_nm=far, points_nm=points, active=active, regular=regular,
                electric_terms=[{m: np.einsum("tub,ubc->tuc", v, frame) for m, v in row.items()}
                                for row in fields])
