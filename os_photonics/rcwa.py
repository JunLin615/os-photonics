"""Eigenmode RCWA for stratified, piecewise-constant 1D gratings."""
import json
import math
import sys

try:
    import numpy as np
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    np = None


def _real(x, positive=True):
    if type(x) not in (int, float) or not math.isfinite(x) or positive and x <= 0:
        raise ValueError("expected finite number" + (" > 0" if positive else ""))
    return x


def _index(value):
    if isinstance(value, list) and len(value) == 2:
        n, k = value
        if _real(k, False) < 0:
            raise ValueError("gain unsupported")
        return complex(_real(n), k)
    return complex(_real(value))


def _fourier(layer, period, m):
    if set(layer) - {"thickness_nm", "segments", "shift_nm"}:
        raise ValueError("unknown layer field")
    width, eps = [], []
    for w, n in layer["segments"]:
        width.append(_real(w) / period)
        eps.append(_index(n)**2)
    if not math.isclose(math.fsum(width), 1, abs_tol=1e-12, rel_tol=0):
        raise ValueError("segment widths must sum to period_nm")
    center = np.cumsum(width) - np.array(width)/2 - .5
    center += (_real(layer.get("shift_nm", 0), False) % period)/period
    # Analytic Fourier integrals at each distinct difference frequency.
    freq = np.arange(1-len(m), len(m))[:, None]
    factors = width * np.sinc(freq*width) * np.exp(-2j*np.pi*freq*center)
    lookup = m[:, None] - m + len(m)-1
    return factors, np.array(eps), lookup


def _basis(layer, period, m, kx, tm):
    factors, eps, lookup = _fourier(layer, period, m)
    e = (factors @ eps)[lookup]
    eye = np.eye(len(m))
    if tm:
        b = (factors @ (1/np.array(eps)))[lookup]
        a = eye - kx[:, None]*np.linalg.solve(e, np.diag(kx))
    else:
        b, a = eye, e - np.diag(kx*kx)
    values, u = np.linalg.eig(np.linalg.solve(b, a))
    q = np.sqrt(values.astype(complex))
    # Real negative eigenvalues can acquire tiny signed imaginary noise.
    q = np.where(q.imag < -1e-12, -q, q)
    q = q.real + 1j*np.maximum(q.imag, 0)
    if np.min(abs(q)) < 1e-7:
        raise ValueError("layer mode at cutoff")
    return u, (b @ u)*q, q


def _pairs(v):
    return np.stack([v.real, v.imag], axis=-1).tolist()


def _run(layers, period, wavelength, angle, front, back, tm, M, samples):
    m = np.arange(-M, M+1)
    kx = front*math.sin(math.radians(angle)) + m*wavelength/period
    k0 = 2*np.pi/wavelength
    eye = np.eye(len(m))
    if (M+1)*wavelength/period - abs(kx[M]) <= max(front, back):
        raise ValueError("retain all exterior propagating orders")
    def exterior(n):
        q = np.sqrt((n*n-kx*kx).astype(complex))
        if min(abs(q)) < 1e-7:
            raise ValueError("exterior order at cutoff")
        return eye, np.diag(q/n**2 if tm else q), q
    modes = [exterior(front)] + [_basis(l, period, m, kx, tm) for l in layers] + [exterior(back)]
    depths = [0] + [_real(l["thickness_nm"]) for l in layers]
    source = modes[0][1][M, M].real
    reflection, steps = _cascade(modes, k0, depths)
    drive = eye[M]
    reflected = reflection @ drive
    losses, fields = [], []
    for j, (r, t, phase) in enumerate(reversed(steps)):
        down = phase*drive
        if j:
            u, v, q = modes[j]
            up = r @ down
            def state(a, b):
                return u@(a+b), v@(a-b)
            def flux(pair):
                return np.vdot(*pair).real/source
            losses.append(float(flux(state(drive, phase*up))-flux(state(down, up))))
            for z in samples.get(j-1, []):
                if not 0 <= _real(z, False) <= depths[j]:
                    raise ValueError("local sample outside layer")
                f, g = state(np.exp(1j*k0*z*q)*drive, np.exp(1j*k0*(depths[j]-z)*q)*up)
                fields.append(dict(layer=j-1, local_nm=z, U=_pairs(f), V=_pairs(g),
                                   flux=float(flux((f, g)))))
        drive = t @ down
    orders = []
    for side, outgoing, waves in (("R", modes[0], reflected), ("T", modes[-1], drive)):
        for i, y in enumerate(outgoing[1].diagonal().real):
            if y > 0:
                amp = waves[i]*math.sqrt(y/source)
                # TM power wave uses Hy, hence p = s cross direction on both sides.
                orders.append(dict(side=side, m=int(m[i]), amplitude=_pairs(amp),
                                   power=float(abs(amp)**2), kx_over_k0=float(kx[i]),
                                   kz_over_k0=float(outgoing[2][i].real)*(1 if side=="T" else -1)))
    R, T = [sum(o["power"] for o in orders if o["side"] == s) for s in "RT"]
    return dict(orders=orders, R=R, T=T, A=sum(losses), layer_absorption=losses,
                balance_error=1-R-T-sum(losses), fields=fields)


def _cascade(modes, k0, depths):
    eye = np.eye(len(modes[0][2]))
    # Reflect the entire remaining stack into each modal basis. Reference
    # forward waves at the top and backward waves at the bottom of a layer.
    reflection = np.zeros_like(eye)
    steps = []
    for j in reversed(range(len(depths))):
        u, v, q = modes[j]
        w, h, _ = modes[j+1]
        lhs = np.block([[u, -w@(eye+reflection)], [-v, -h@(eye-reflection)]])
        r, t = np.split(np.linalg.solve(lhs, -np.vstack((u, v))), 2)
        phase = np.exp(1j*k0*depths[j]*q)
        steps.append((r, t, phase))
        reflection = phase[:, None]*r*phase
    return reflection, steps


def _validate(source, wavelength_nm, period_nm, layers, harmonics,
          tolerance, incident_n=1, substrate_n=1, angle_deg=0, samples=None):
    if not isinstance(source, str) or not source.strip():
        raise ValueError("source required")
    if not layers or abs(_real(angle_deg, False)) >= 90:
        raise ValueError("require layers and forward incidence")
    if len(harmonics) != 2 or any(type(m) is not int or m < 0 for m in harmonics) or harmonics[0] >= harmonics[1]:
        raise ValueError("two increasing nonnegative harmonic cutoffs required")
    _real(tolerance)
    samples_by_layer = {}
    for sample in ([] if samples is None else samples):
        j = sample["layer"]
        if type(j) is not int or not 0 <= j < len(layers):
            raise ValueError("invalid layer number")
        samples_by_layer.setdefault(j, []).append(sample["local_nm"])
    for number in (period_nm, wavelength_nm, incident_n, substrate_n):
        _real(number)
    return samples_by_layer


def solve(*, source, wavelength_nm, period_nm, layers, polarization, harmonics,
          tolerance, incident_n=1, substrate_n=1, angle_deg=0, samples=None,
          azimuth_deg=0):
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if polarization == "jones":
        return conical(source=source, wavelength_nm=wavelength_nm, period_nm=period_nm,
                       layers=layers, harmonics=harmonics, tolerance=tolerance,
                       incident_n=incident_n, substrate_n=substrate_n,
                       angle_deg=angle_deg, azimuth_deg=azimuth_deg, samples=samples)
    if polarization not in ("s", "p") or _real(azimuth_deg, False) != 0:
        raise ValueError("use polarization=jones for conical incidence")
    samples_by_layer = _validate(source, wavelength_nm, period_nm, layers, harmonics,
                                 tolerance, incident_n, substrate_n, angle_deg, samples)
    args = (layers, period_nm, wavelength_nm, angle_deg,
            incident_n, substrate_n, polarization=="p")
    coarse = _run(*args, harmonics[0], {})
    fine = _run(*args, harmonics[1], samples_by_layer)
    changes = [abs(complex(*a["amplitude"])-complex(*b["amplitude"]))
               for a, b in zip(coarse["orders"], fine["orders"])]
    loss_change = max(abs(a-b) for a,b in zip(coarse["layer_absorption"],fine["layer_absorption"]))
    change = max(max(changes), loss_change, abs(fine["balance_error"]),
                 *(abs(fine[k]-coarse[k]) for k in ("R","T","A")))
    result = dict(schema="os-photonics/rcwa/1", source=source, wavelength_nm=wavelength_nm,
                  period_nm=period_nm, incident_n=incident_n, substrate_n=substrate_n,
                  angle_deg=angle_deg, layers=layers, polarization=polarization,
                  harmonics=harmonics, tolerance=tolerance, coarse=coarse, fine=fine,
                  status="within_tolerance" if change <= tolerance else "unresolved",
                  max_change=change, amplitude_changes=changes, layer_change=loss_change)
    json.dumps(result, allow_nan=False)
    return result


def _vector_basis(material, K, J):
    """State e=(Ex,Ey), h=Z0(Hy,-Hx), with de/d(ik0 z)=P h, dh/d(ik0 z)=Q e."""
    factors, eps, lookup = material
    direct = (factors @ eps)[lookup]
    inverse = (factors @ (1/eps))[lookup]
    normal = np.linalg.inv(inverse)
    longitudinal = -np.linalg.solve(direct, K.T)
    zero = np.zeros_like(direct)
    P = np.eye(len(K)) + K @ longitudinal
    Q = np.block([[normal, zero], [zero, direct]]) - J @ J.T
    values, e = np.linalg.eig(P @ Q)
    q = np.sqrt(values.astype(complex))
    # For lossless layers remove spurious imaginary parts of positive roots.
    # For lossy layers choose the decaying branch, including negative phase.
    if not np.any(eps.imag):
        q = np.where(abs(q.imag) < 1e-12, q.real, q)
    q = np.where(q.imag < 0, -q, q)
    if min(abs(q)) < 1e-7:
        raise ValueError("layer mode at cutoff")
    h = (Q @ e)/q
    return (e, h, q), normal, longitudinal


def _axial_products(q, depth, k0):
    """Exact z integral of conjugate mode i times mode j, both directions."""
    phase = np.exp(1j*k0*depth*q)
    one = np.ones_like(q)
    first = np.r_[one, phase]
    last = np.r_[phase, one]
    rate = 1j*k0*depth*np.r_[q, -q]
    delta = rate.conj()[:, None] + rate
    # Evaluate from the larger endpoint so no growing exponential is formed.
    right = delta.real > 0
    arg = np.where(right, -delta, delta)
    value = np.divide(np.expm1(arg), arg, out=np.ones_like(arg), where=arg != 0)
    return depth*value*np.where(right, np.outer(last.conj(), last),
                                np.outer(first.conj(), first))


def _segment_loss(material, modes, normal, longitudinal, drives, depth, k0, incident):
    """Joule integrals from internal modes alone. Reconstruct Ex as Dx/epsilon."""
    factors, eps, lookup = material
    e, h, q = modes
    dx = normal @ e[:len(lookup)]
    ey = e[len(lookup):]
    ez = longitudinal @ h
    dx, ey, ez = np.hstack((dx, dx)), np.hstack((ey, ey)), np.hstack((ez, -ez))
    axial = _axial_products(q, depth, k0)
    losses = []
    for perm, weights in zip(eps, factors.T):
        if not perm.imag:
            losses.append(np.zeros((2, 2), complex))
            continue
        gram = weights[lookup]
        lateral = (dx.conj().T @ gram @ dx / abs(perm)**2
                   + ey.conj().T @ gram @ ey + ez.conj().T @ gram @ ez)
        form = (k0*perm.imag/incident)*(drives.conj().T @ (axial*lateral) @ drives)
        losses.append((form + form.conj().T)/2)
    return losses


def _norm(a):
    return float(np.linalg.norm(a, ord=2))


def _vector_run(layers, period, wavelength, theta, phi, front, back, M, samples):
    m = np.arange(-M, M+1)
    N = len(m)
    k0 = 2*np.pi/wavelength
    radial = np.array([math.cos(phi), math.sin(phi)])
    s_in = np.array([-radial[1], radial[0]])
    kx0, ky = front*math.sin(theta)*radial
    kx = kx0 + m*wavelength/period
    outside = (M+1)*wavelength/period - abs(kx0)
    if outside <= math.sqrt(max(front, back)**2 - ky**2):
        raise ValueError("retain all exterior propagating orders")
    K = np.vstack((np.diag(kx), ky*np.eye(N)))
    J = np.vstack((-ky*np.eye(N), np.diag(kx)))

    def exterior(n):
        q = np.sqrt((n*n-kx*kx-ky*ky).astype(complex))
        if min(abs(q)) < 1e-7:
            raise ValueError("exterior order at cutoff")
        return np.eye(2*N), np.diag(np.tile(q, 2)) + (K/q) @ K.T, np.tile(q, 2)

    materials = [_fourier(layer, period, m) for layer in layers]
    basis = [_vector_basis(material, K, J) for material in materials]
    modes = [exterior(front)] + [b[0] for b in basis] + [exterior(back)]
    depths = [0] + [_real(layer["thickness_nm"]) for layer in layers]
    reflection, steps = _cascade(modes, k0, depths)
    drive = np.zeros((2*N, 2), complex)
    drive[[M, M+N]] = np.column_stack((math.cos(theta)*radial, s_in))
    incident = front*math.cos(theta)
    reflected = reflection @ drive
    fields, losses, segments, errors = [], [], [], []
    for j, (r, t, phase) in enumerate(reversed(steps)):
        down = phase[:, None]*drive
        if j:
            (e, h, q), normal, longitudinal = basis[j-1]
            up = r @ down

            def state(a, b):
                E = e @ (a+b)
                H = h @ (a-b)
                power = E.conj().T @ H
                return E, H, (power + power.conj().T)/(2*incident)

            top = state(drive, phase[:, None]*up)[2]
            bottom = state(down, up)[2]
            losses.append(top-bottom)
            parts = _segment_loss(materials[j-1], modes[j], normal, longitudinal,
                                  np.vstack((drive, up)), depths[j], k0, incident)
            segments.append(parts)
            errors.append(_norm(sum(parts)-losses[-1]))
            for z in samples.get(j-1, []):
                if not 0 <= _real(z, False) <= depths[j]:
                    raise ValueError("local sample outside layer")
                E, H, flux = state(np.exp(1j*k0*z*q[:, None])*drive,
                                   np.exp(1j*k0*(depths[j]-z)*q[:, None])*up)
                fields.append(dict(layer=j-1, local_nm=z, flux=_pairs(flux),
                                   E=_pairs(np.stack((E[:N], E[N:], longitudinal @ H), axis=1)),
                                   Z0H=_pairs(np.stack((-H[N:], H[:N], J.T @ E), axis=1)),
                                   Dx_over_eps0=_pairs(normal @ E[:N])))
        drive = t @ down

    orders, matrices, totals = [], [], []
    for side, n, sign, outer, waves in (("R", front, -1, modes[0], reflected),
                                        ("T", back, 1, modes[-1], drive)):
        total = np.zeros((2, 2), complex)
        for i, q in enumerate(outer[2][:N].real):
            if not q:
                continue
            rho = math.hypot(kx[i], ky)
            s = np.array([-ky, kx[i]])/rho if rho > 1e-14 else s_in
            if s @ s_in < 0:
                s = -s
            tangential = np.array([s[1], -s[0]])
            project = np.vstack((sign*n/q*tangential, s))
            matrix = math.sqrt(q/incident)*project @ waves[[i, i+N]]
            matrices.append(matrix)
            total += matrix.conj().T @ matrix
            direction = np.array([kx[i], ky, sign*q])/n
            axis = np.r_[s, 0]
            orders.append(dict(side=side, m=int(m[i]), direction=direction.tolist(),
                               p=np.cross(axis, direction).tolist(), s=axis.tolist(),
                               jones=_pairs(matrix), power=np.sum(abs(matrix)**2, axis=0).tolist()))
        totals.append(total)
    totals.append(sum(losses))
    balance = np.eye(2)-sum(totals)
    result = dict(orders=orders, fields=fields, incident_flux_factor=incident,
                  kx_over_k0=kx.tolist(), ky_over_k0=float(ky),
                  R=_pairs(totals[0]), T=_pairs(totals[1]), A=_pairs(totals[2]),
                  layer_absorption=_pairs(np.array(losses)),
                  segment_absorption=[_pairs(np.array(row)) for row in segments],
                  layer_joule_error=errors, balance_error=_norm(balance))
    return result, matrices, totals, losses, [x for row in segments for x in row]


def conical(*, source, wavelength_nm, period_nm, layers, harmonics, tolerance,
            incident_n=1, substrate_n=1, angle_deg=0, azimuth_deg=0, samples=None):
    """Power-wave Jones orders and Hermitian power fractions in p,s order."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    probes = _validate(source, wavelength_nm, period_nm, layers, harmonics,
                       tolerance, incident_n, substrate_n, angle_deg, samples)
    args = (layers, period_nm, wavelength_nm, math.radians(angle_deg),
            math.radians(_real(azimuth_deg, False)), incident_n, substrate_n)
    low = _vector_run(*args, harmonics[0], {})
    high = _vector_run(*args, harmonics[1], probes)
    changes = {key: [_norm(x-y) for x, y in zip(a, b)]
               for key, a, b in zip(("orders", "totals", "layers", "segments"), low[1:], high[1:])}
    change = max(high[0]["balance_error"], max(high[0]["layer_joule_error"]),
                 *(max(v) for v in changes.values()))
    result = dict(schema="os-photonics/rcwa-conical/1", source=source, wavelength_nm=wavelength_nm,
                  period_nm=period_nm, incident_n=incident_n, substrate_n=substrate_n,
                  angle_deg=angle_deg, azimuth_deg=azimuth_deg, layers=layers, polarization="jones",
                  harmonics=harmonics, tolerance=tolerance, coarse=low[0], fine=high[0],
                  status="within_tolerance" if change <= tolerance else "unresolved",
                  max_change=change, changes=changes)
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
