"""Two-sided stratified dielectric with rotating biaxial principal axes."""

from math import ceil, exp, expm1, log2, pi

import numpy as np
from scipy.linalg import expm

from . import film_instrument
from ._film_box import _div, _mul
from .film_accept import _index


def _span(x, low=0):
    a, b = np.broadcast_to(np.asarray(x, float), (2,))
    if not (low < a <= b and np.isfinite([a, b]).all()):
        raise ValueError("invalid interval")
    return (a+b)/2, (b-a)/2


def _material(index, wave, error):
    w, dw = wave
    cuts = {w-dw, w+dw}
    n = _index(index, cuts)
    center = n(w)
    if not np.isfinite(error) or not 0 <= error < min(n(x).real for x in cuts):
        raise ValueError("expected passive positive index throughout process")
    disk = center, max(abs(center-n(x)) for x in cuts)+error
    return _mul(disk, disk)


def _product(left, right):
    a, r = left
    b, s = right
    return a@b, abs(a)@s + r@(abs(b)+s)


def _tilted(materials, angles, transverse, signed):
    # Rotations in the ordered Ey, Ex, Ez frame. First choose the tilt
    # azimuth, then tilt the normal, then roll the two transverse axes.
    (a, da), (b, db), (g, dg) = angles
    u = np.array([np.cos(a), np.sin(a), 0.])
    v = np.array([-np.sin(a), np.cos(a), 0.])
    z = np.array([0., 0., 1.])
    u, z = u*np.cos(b)-z*np.sin(b), z*np.cos(b)+u*np.sin(b)
    axes = np.column_stack([u*np.cos(g)+v*np.sin(g), v*np.cos(g)-u*np.sin(g), z])
    indices, errors = zip(*materials)
    eps = (axes*indices)@axes.T
    # Separate the isotropic part before bounding the two projector motions.
    de = max(errors)+sum(abs(x-indices[2]) for x in indices[:2])*min(1., da+db+dg)
    h, dh = transverse
    x, dx = signed
    zero = np.zeros((2, 2))
    base = np.block([[zero, np.eye(2)], [eps[:2, :2]-np.diag([h, 0]), zero]])
    # Eliminate Ez using Dz = -kx Z0 Hy / k0. The two linear terms
    # reverse sign with transverse momentum. Complex eps is symmetric.
    row = np.array([*eps[:2, 2], 0, x])
    inv, di = _div((1., 0.), (eps[2, 2], de))
    update = np.outer(np.roll(row, 2), row)
    length = np.linalg.norm(row)
    dr = np.hypot(dx, de)
    delta = de+dh+di*length**2+(abs(inv)+di)*dr*(2*length+dr)
    return base-inv*update, delta, eps


def _generator(layer, wave, transverse, signed):
    # [Ey, Ex, -Z0 Hx, Z0 Hy], propagation along +z, exp(-i wt).
    h, dh = transverse
    thickness = _span(layer["thickness_nm"])
    alpha, da = np.deg2rad(_span(layer.get("axis_deg", 0), -np.inf))
    u, v, z = [_material(layer[k], wave, layer.get("index_error", 0))
               for k in ("n_u", "n_v", "n_z")]
    tilt, roll = [np.deg2rad(_span(layer.get(k, 0), -np.inf))
                  for k in ("tilt_deg", "roll_deg")]
    if tilt.any() or roll.any():
        matrix, variation, eps = _tilted((u, v, z), ((alpha, da), tilt, roll), transverse, signed)
    else:
        axis = np.array([np.cos(alpha), np.sin(alpha)])
        projector = np.outer(axis, axis)
        eye = np.eye(2)
        c = v[0]*eye + (u[0]-v[0])*projector - np.diag([h, 0])
        # Norm of the difference between rotated rank-one projectors is |sin(delta)|.
        dc = max(u[1], v[1])+abs(u[0]-v[0])*min(da, 1)+dh
        t, dt = _div(transverse, z)
        b = np.diag([1, 1-t])
        zero = np.zeros_like(eye)
        matrix = np.block([[zero, b], [c, zero]])
        variation = max(dc, dt)
        eps = np.diag([0j, 0j, z[0]])
        eps[:2, :2] = c+np.diag([h, 0])
    scale, ds = _div(_mul(thickness, (2*pi, 0)), wave)
    generator = 1j*scale*matrix
    norm = np.linalg.norm(generator, 2)
    delta = scale*variation+ds*(norm/scale+variation)
    return generator, delta, eps, thickness[0]


def _section(generator, delta):
    # Only exponentiate a short transfer section. Double in power-wave
    # coordinates to avoid exponentiating the growing solution across glass.
    norm = np.linalg.norm(generator, 2)
    splits = max(0, ceil(log2(max(norm+delta, 1))))
    m = 2**splits
    radius = exp(norm/m)*expm1(delta/m)
    small = expm(generator/m), np.full((4, 4), radius)
    step = _scatter(small, _PLUS, _MINUS, _PLUS, _MINUS)
    for _ in range(splits):
        step = _join(step, step)
    return step


def _port(n, transverse, sign):
    h, dh = transverse
    if n*n <= h+dh:
        raise ValueError("need two transparent propagating ports")
    def basis(h):
        q = np.sqrt(n*n-h)
        y = np.sqrt([q, n*n/q])
        return np.vstack([np.diag(1/y), sign*np.diag(y)])
    center = basis(h)
    return center, np.maximum(abs(center-basis(h-dh)), abs(center-basis(h+dh)))


def _columns(left, right):
    return tuple(np.hstack(pair) for pair in zip(left, right))


def _negative(x):
    return -x[0], x[1]


def _pairs(x):
    return np.stack([x.real, x.imag], axis=-1).tolist()


def _flux(field):
    e, h = np.split(field, 2)
    return np.vdot(e, h).real


# Auxiliary unit admittance wave coordinates. These work even when the
# modes of the material are degenerate or evanescent.
_PLUS, _MINUS = [_port(1, (0, 0), sign) for sign in (1, -1)]
_ID = np.eye(4), np.zeros((4, 4))


def _linear(lhs, rhs):
    a, da = lhs
    b, db = rhs
    if np.linalg.cond(a) > 1e11:
        raise ArithmeticError("ill-conditioned scattering connection")
    center = np.linalg.solve(a, b)
    inverse = abs(np.linalg.inv(a))
    feedback = inverse@da
    if np.linalg.norm(feedback, np.inf) >= 1:
        return center, None
    radius = np.linalg.solve(np.eye(4)-feedback, inverse@(db+da@abs(center)))
    return center, radius


def _scatter(step, a, b, c, d):
    return _linear(_columns(_product(step, b), _negative(c)),
                   _columns(_negative(_product(step, a)), d))


def _blocks(left, right):
    # [forward, backward] at cut = loop @ cut + source @ outer inputs
    return (np.block([[np.zeros((2, 2)), left[2:, 2:]],
                      [right[:2, :2], np.zeros((2, 2))]]),
            np.block([[left[2:, :2], np.zeros((2, 2))],
                      [np.zeros((2, 2)), right[:2, 2:]]]))


def _outer(a, b):
    # outer outputs = direct @ outer inputs + emit @ cut
    direct = np.zeros((4, 4), dtype=np.result_type(a, b))
    direct[:2, :2], direct[2:, 2:] = a[:2, :2], b[2:, 2:]
    emit = np.zeros_like(direct)
    emit[:2, 2:], emit[2:, :2] = a[:2, 2:], b[2:, :2]
    return direct, emit


def _join(left, right, *, cut=False):
    a, da = left
    b, db = right
    loop, source = _blocks(a, b)
    unresolved = da is None or db is None
    dl, ds = _ID[1], _ID[1]
    if not unresolved:
        dl, ds = _blocks(da, db)
    field, radius = _linear((np.eye(4)-loop, dl), (source, ds))
    if unresolved:
        radius = None
    if cut:
        return field, radius
    direct, emit = _outer(a, b)
    center = direct+emit@field
    if radius is None:
        return center, None
    de, dd = _outer(da, db)
    return center, de+abs(emit)@radius+dd@(abs(field)+radius)


def _sample(field, eps, x, wavelength):
    ey, ex, hx_neg, hy = field
    ez = -(eps[2, :2]@field[:2]+x*hy)/eps[2, 2]
    electric = np.array([ey, ex, ez])
    loss = 2*pi/wavelength*np.vdot(electric, eps.imag@electric).real
    return (_pairs(electric[[1, 0, 2]]), _pairs(np.array([-hx_neg, hy, x*ey])),
            float(loss))


def solve(layers, *, wavelength_nm, angle_deg=0, incident_n=1., exit_n=1.,
          depth_fractions=None, incident=((1, 0), (0, 0), (0, 0), (0, 0))):
    """Center S and continuous element radii. Inputs front s,p then rear s,p."""
    wave = _span(wavelength_nm)
    theta, dt = _span(angle_deg, -90)
    if theta+dt >= 90 or not (0 < incident_n < np.inf and 0 < exit_n < np.inf):
        raise ValueError("invalid exterior")
    def kx(a):
        return incident_n*np.sin(np.deg2rad(a))
    def h2(a):
        return kx(a)**2
    x = kx(theta)
    signed = x, max(kx(theta+dt)-x, x-kx(theta-dt))
    h = h2(theta)
    transverse = h, max(h2(abs(theta)+dt)-h, h-h2(max(0, abs(theta)-dt)))
    a, b = [_port(incident_n, transverse, s) for s in (1, -1)]
    c, d = [_port(exit_n, transverse, s) for s in (1, -1)]
    incident = film_instrument._array(incident, (4, 2))
    drive = incident[:, 0]+1j*incident[:, 1]
    depths = np.asarray([0., 1.] if depth_fractions is None else depth_fractions, float)
    if (depths.ndim != 1 or depths.size < 2 or depths[0] != 0 or depths[-1] != 1
            or not np.all(np.diff(depths) > 0)):
        raise ValueError("use increasing depth fractions from 0 to 1")
    sections, materials = [], []
    with np.errstate(over="raise", invalid="raise"):
        for layer in layers:
            g, dg, eps, thickness = _generator(layer, wave, transverse, signed)
            materials.append((eps, thickness))
            for fraction in np.diff(depths):
                sections.append(_section(g*fraction, dg*fraction))
        left = _scatter(_ID, a, b, _PLUS, _MINUS)
        right = _scatter(_ID, _PLUS, _MINUS, c, d)
        suffix = [right]
        for step in reversed(sections):
            suffix.append(_join(step, suffix[-1]))
        matrix, error = _join(left, suffix[-1])
        resolved = error is not None
        if not resolved:
            error = 1+abs(matrix)
        out = matrix@drive
        fields, flux, bounds = [], [], []
        basis = np.hstack((_PLUS[0], _MINUS[0]))
        for i, back in enumerate(reversed(suffix)):
            if i:
                left = _join(left, sections[i-1])
            inner, radius = _join(left, back, cut=True)
            field = basis@(inner@drive)
            fields.append(field)
            flux.append(_flux(field))
            if radius is None:
                bounds.append(np.inf)
            else:
                e, h = np.split(abs(field), 2)
                de, dh = np.split(abs(basis)@radius@abs(drive), 2)
                bounds.append(de@h+(e+de)@dh)
    stride = len(depths)-1
    heat = -np.diff(flux[::stride])
    spread = np.array(bounds[stride::stride])+bounds[:-1:stride]
    power = np.vdot(drive, drive).real
    ranges = np.clip(np.column_stack([heat-spread, heat+spread]), 0, power)
    result = dict(S=_pairs(matrix), radius=error.tolist(), resolved=resolved,
                  outgoing=_pairs(out), layer_W=heat.tolist(),
                  layer_range_W=ranges.tolist(),
                  balance_W=float(np.sum(abs(drive)**2-abs(out)**2)-flux[0]+flux[-1]))
    if depth_fractions is not None:
        result["profiles"] = []
        for i, (eps, thickness) in enumerate(materials):
            block = slice(i*stride, (i+1)*stride+1)
            samples = [_sample(f, eps, x, wave[0]) for f in fields[block]]
            electric, magnetic, loss = map(list, zip(*samples))
            result["profiles"].append(dict(depth_nm=(depths*thickness).tolist(),
                E=electric, Z0H=magnetic, loss_W_nm=loss, flux_W=flux[block],
                slice_W=(-np.diff(flux[block])).tolist()))
    return result


def _fabricate(layers, process):
    for layer in layers:
        result = dict(layer)
        if "group" in layer:
            step = process[layer["group"]]
            if set(step)-{"scale", "rotation_deg", "delta_n", "tilt_offset_deg", "roll_offset_deg"}:
                raise ValueError("unknown process parameter")
            result["thickness_nm"] = np.asarray(layer["thickness_nm"])*step.get("scale", 1.)
            result["axis_deg"] = np.asarray(layer.get("axis_deg", 0))+step.get("rotation_deg", 0.)
            for name in ("tilt", "roll"):
                result[name+"_deg"] = np.asarray(layer.get(name+"_deg", 0))+step.get(name+"_offset_deg", 0.)
            for key in ("n_u", "n_v", "n_z"):
                n = layer[key]
                shift = step.get("delta_n", 0.)
                if isinstance(n, dict):
                    result[key] = dict(n, samples=[[w, x+shift, k] for w, x, k in n["samples"]])
                elif isinstance(n, list):
                    result[key] = [n[0]+shift, n[1]]
                else:
                    result[key] = n+shift
        yield result


def transfer(model, candidates, exposures, *, witness_limit_A):
    """Filter shared deposition hypotheses on witnesses only. Predict parts separately."""
    if not 0 <= witness_limit_A < np.inf or not candidates:
        raise ValueError("supply hypotheses and an absolute witness tolerance")
    used = {o["id"].strip() for o in model["observations"]}
    records = []
    groups = ("witness", "product")
    for obs in exposures:
        name = obs["id"].strip()
        if not name or name in used or obs["split"] not in groups:
            raise ValueError("use distinct witness and product records")
        used.add(name)
        observed = obs.get("current_A")
        if observed is not None and (not np.isfinite(observed) or
                obs["kind"] not in ("synthetic", "measured") or not obs["source"].strip()):
            raise ValueError("label finite observations with source and kind")
        if not obs["states"]:
            raise ValueError("need incoherent states")
        records.append(obs)
    reports = {}
    for key, process in candidates.items():
        results, tests = [], []
        for obs in records:
            rays = []
            for state in obs["states"]:
                data = solve(_fabricate(state["layers"], process),
                             wavelength_nm=state["wavelength_nm"], angle_deg=state["angle_deg"],
                             incident=state["incident"])
                start = 0 if model["port"] == "reflection" else 2
                rays.append(dict(wavelength_nm=state["wavelength_nm"], angle_deg=state["angle_deg"],
                                 sp_sqrt_W=data["outgoing"][start:start+2]))
            item = film_instrument.read(model, rays)
            residual = None
            if item["current_A"] is not None and obs.get("current_A") is not None:
                residual = item["current_A"]-obs["current_A"]
            if obs["split"] == "witness":
                tests.append(None if residual is None else abs(residual) <= witness_limit_A)
            results.append(dict(item, id=obs["id"], split=obs["split"], residual_A=residual))
        status = ("excluded" if False in tests else "incomplete" if not tests or None in tests
                  else "retained")
        reports[key] = dict(witness_status=status, predictions=results)
    return dict(candidates=candidates, exposures=records, reports=reports,
                witness_limit_A=witness_limit_A, calibration_source=model["source"])


def current_range(model, states, *, process=None):
    """Enclose calibrated exposure current over continuous films and detector cells."""
    if not states or model["port"] not in ("reflection", "transmission"):
        raise ValueError("supply illuminated states and a calibrated port")
    if model["status"] not in ("physical", "boundary"):
        return dict(status=model["status"], current_range_A=None)
    axes = film_instrument._axes(model)
    ranges, missing = [], []
    for i, state in enumerate(states):
        vertices = []
        for axis, name in zip(axes, ("wavelength_nm", "angle_deg")):
            lo, hi = np.broadcast_to(np.asarray(state[name],float),(2,))
            if not np.isfinite([lo,hi]).all() or hi < lo:
                raise ValueError("invalid illumination interval")
            if lo < axis[0] or hi > axis[-1]:
                missing.append(i)
                break
            vertices.append(sorted({lo, hi, *axis[(lo < axis) & (axis < hi)]}))
        ranges.append(vertices)
    if missing:
        return dict(status="uncovered", missing_indices=missing, current_range_A=None)

    # First column gives fitted current. Others are coordinates in the
    # common whitened calibration space. Count the dark row only once.
    size = 4*len(axes[0])*len(axes[1])+1
    root = film_instrument._array(model["covariance_root"], (size,size))
    beta = np.r_[np.array(model["response_A_W"]).ravel(), model["dark_A"]]
    columns = np.column_stack((beta,root))
    low = columns[-1].copy()
    high = low.copy()
    start = 0 if model["port"] == "reflection" else 2
    arm = slice(start,start+2)
    center = []
    for state,(waves,angles) in zip(states,ranges):
        layers = state["layers"] if process is None else _fabricate(state["layers"],process)
        data = solve(layers, wavelength_nm=state["wavelength_nm"], angle_deg=state["angle_deg"],
                     incident=state["incident"])
        if not data["resolved"]:
            return dict(status="unresolved", state_index=len(center), current_range_A=None)
        field = np.array(data["outgoing"])[arm]
        s,p = field@[1,1j]
        u,v = np.array(data["radius"])[arm]@abs(np.array(state["incident"])@[1,1j])
        cross = 2*(abs(s)*v+abs(p)*u+u*v)
        spread = np.array([u*(2*abs(s)+u), v*(2*abs(p)+v), cross, cross])
        center.append(dict(sp_sqrt_W=field.tolist(),wavelength_nm=(waves[0]+waves[-1])/2,
                           angle_deg=(angles[0]+angles[-1])/2))
        # Every fixed-field response is bilinear inside a calibration cell.
        # Bound each vertex over the same two complex field disks.
        lower, upper = [], []
        for w in waves:
            for a in angles:
                coeff = np.zeros((4,size+1))
                for i,x in film_instrument._weights(axes[0],w):
                    for j,y in film_instrument._weights(axes[1],a):
                        offset = 4*(i*len(axes[1])+j)
                        coeff += (x*y)*columns[offset:offset+4]
                sp = s.conjugate()*p
                nominal = np.array([abs(s)**2,abs(p)**2,2*sp.real,-2*sp.imag])@coeff
                radius = spread@abs(coeff)
                lower.append(nominal-radius)
                upper.append(nominal+radius)
        low += np.min(lower,axis=0)
        high += np.max(upper,axis=0)
    sigma = np.linalg.norm(np.maximum(abs(low[1:]),abs(high[1:])))
    if not np.isfinite([low[0],high[0],sigma]).all():
        raise ArithmeticError("unresolved calibrated range")
    return dict(status="covered", current_range_A=[float(low[0]),float(high[0])],
                calibration_sigma_upper_A=float(sigma), center=film_instrument.read(model,center),
                calibration_source=model["source"])
