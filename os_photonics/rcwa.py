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


def _basis(layer, period, m, kx, tm):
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


def solve(*, source, wavelength_nm, period_nm, layers, polarization, harmonics,
          tolerance, incident_n=1, substrate_n=1, angle_deg=0, samples=None):
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if not isinstance(source, str) or not source.strip() or polarization not in ("p", "s"):
        raise ValueError("source and s or p required")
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
    args = (layers, _real(period_nm), _real(wavelength_nm), angle_deg,
            _real(incident_n), _real(substrate_n), polarization=="p")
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


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
