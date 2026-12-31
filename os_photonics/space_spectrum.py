"""Independent narrowband scientific imaging through finite, decentered film stacks."""
from collections import deque
import json
import sys
from types import SimpleNamespace

import numpy as np

from .space_coated import _Flight, _power
from .space_guide import _complex, _pairs, _real
from .space_paths import C, _grid


def _stack(wave, sine, h, index):
    """Power S and per-layer Hermitian absorption forms for unit incidence on either side."""
    n = np.r_[1., index, 1.]
    kz = np.sqrt(n*n-sine*sine)
    phase = np.r_[1., np.exp(2j*np.pi*kz[1:-1]*h/wave), 1.]
    operators, forms = [], []
    for y in (kz, n*n/kz):
        # Unknowns [F0,B0,F1,B1,...] at the entrance of each travelling wave.
        # Only decaying exponentials, even in opaque films.
        basis = np.eye(2*len(n))
        f, b = basis[::2], basis[1::2]
        def fields(u, v):
            return u+v, y[:, None]*(u-v)
        el, hl = fields(f, phase[:, None]*b)
        er, hr = fields(phase[:, None]*f, b)
        A = np.vstack((f[0], b[-1], er[:-1]-el[1:], hr[:-1]-hl[1:]))
        x = np.linalg.solve(A, basis[:, :2])
        operators.append(np.stack((x[1], x[-2])))
        def flux(e, h):
            z = (e@x).conj()[:, :, None]*(h@x)[:, None, :]
            return (z+z.conj().transpose(0, 2, 1))/(2*y[0].real)
        forms.append((flux(el, hl)-flux(er, hr))[1:-1])
    return np.array(operators), np.array(forms)


def response(*, wavelength_nm, slope_xy, thickness_nm, nk, dnk_per_nm=None,
             delay_sp_s=None):
    """Compute vacuum-terminated s,p scattering and layer loss at one wavelength."""
    wave = float(_real(wavelength_nm, ()))
    slope = np.linalg.norm(_real(slope_xy, (2,)))
    sine = slope/np.hypot(1., slope)
    count = len(thickness_nm)
    h = _real(thickness_nm, (count,))
    n = _complex(nk, (count,))
    if wave <= 0 or count == 0 or np.any((n.real <= 0) | (n.imag < 0) | (h <= 0)):
        raise ValueError("need positive wavelength, thickness and n with passive k")
    S, Q = _stack(wave, sine, h, n)
    Q[:, n.imag == 0] = 0.
    if delay_sp_s is None:
        # d arg(t)/d omega at fixed angle. Hold local optical constants
        # fixed unless supplied with the derivative of the material table.
        dn = 0. if dnk_per_nm is None else _complex(dnk_per_nm, (count,))
        dw = wave*1e-6
        t = S[:, 1, 0]
        if np.any(abs(t) < 1e-12):
            raise ValueError("need explicit delay_sp_s for dark transmission")
        def transmission(delta):
            return _stack(wave+delta, sine, h, n+delta*dn)[0][:, 1, 0]
        derivative = (transmission(dw)-transmission(-dw))/(2*dw)
        delay = -wave**2*np.imag(derivative/t)/(2*np.pi*C*1e6)
    else:
        delay = _real(delay_sp_s, (2,))
    if not np.isfinite(delay).all() or np.any(delay < 0):
        raise ValueError("common causal film delay unresolved")
    return dict(S_sp=_pairs(S), absorption_sp_layer=_pairs(Q), delay_sp_s=delay.tolist())


def _operator(face, row):
    count = len(face["thickness_nm"])
    if "S_sp" in row:
        if (count <= 0 or np.any(_real(face["thickness_nm"], (count,)) <= 0)
                or set(row) != {"wavelength_nm", "S_sp", "absorption_sp_layer", "delay_sp_s"}):
            raise ValueError("need a complete precomputed table and positive thicknesses")
        data = {k:v for k, v in row.items() if k != "wavelength_nm"}
    else:
        data = response(slope_xy=face["slope_xy"], thickness_nm=face["thickness_nm"], **row)
    S = _complex(data["S_sp"], (2, 2, 2))
    Q = _complex(data["absorption_sp_layer"], (2, count, 2, 2))
    delay = _real(data["delay_sp_s"], (2,))
    closure = S.conj().transpose(0, 2, 1)@S+Q.sum(1)
    if (np.any(delay < 0) or np.max(abs(closure-np.eye(2))) > 1e-11
            or np.max(abs(Q-Q.conj().transpose(0, 1, 3, 2))) > 1e-11
            or np.min(np.linalg.eigvalsh(Q)) < -1e-11):
        raise ValueError("require causal delay and passive two-sided loss accounting")
    return data, S, Q


class _Delay:
    """Matched half delays on both sides of a passive multiport."""
    def __init__(self, ticks):
        self.whole = int(ticks)
        frac = ticks-self.whole
        self.a = (1-frac)/(1+frac)
        self.b = np.sqrt(1-self.a**2)
        self.q = deque()
        self.state = 0.

    def __call__(self, x):
        self.q.append(self.a*x+self.b*self.state)
        self.state = self.b*x-self.a*self.state
        return self.q.popleft() if len(self.q) > self.whole else np.zeros_like(x)

    def stored(self):
        return _power(self.state)+sum(map(_power, self.q))


class _Face:
    def __init__(self, face, row, xy, dt):
        slope = _real(face["slope_xy"], (2,))
        offset = xy-_real(face["center_xy_nm"], (2,))
        self.sag = offset@slope
        radius = float(_real(face["radius_nm"], ()))
        if radius <= 0:
            raise ValueError("need positive radius")
        self.mask = (offset**2).sum(-1)+self.sag**2 > radius**2
        p = slope/np.linalg.norm(slope) if slope.any() else np.array([1., 0.])
        self.axes = np.array([[-p[1], p[0]], p])
        z = np.exp(2j*np.pi*self.sag/row["wavelength_nm"])
        self.phase = np.stack((z, z.conj()), -1)[..., None, :]
        self.info, self.S, self.Q = _operator(face, row)
        self.filters = [[_Delay(d/(2*dt)) for d in self.info["delay_sp_s"]] for _ in range(2)]
        self.heat = np.zeros((self.Q.shape[1], *xy.shape[:2]))

    def scatter(self, a, b):
        u = np.stack([a@self.axes.T, b@self.axes.T], -1)*self.phase
        clip = _power(u[self.mask])
        u[self.mask] = 0.
        def delay(i, x):
            return np.stack([f(x[..., k, :]) for k, f in enumerate(self.filters[i])], -2)
        x = delay(0, u)
        self.increment = np.einsum("yxpi,plij,yxpj->lyx", x.conj(), self.Q, x).real
        self.heat += self.increment
        y = delay(1, np.einsum("pij,yxpj->yxpi", self.S, x))*self.phase
        return y[..., 0]@self.axes, y[..., 1]@self.axes, clip

    def stored(self):
        return sum(f.stored() for bank in self.filters for f in bank)


def _pixels(xy, pitch, pixel):
    j = np.asarray(pixel["analyzer_xy"])
    ny, nx, _ = j.shape[:3]
    j = _complex(j, (ny, nx, 2))
    if min(ny, nx) < 1 or np.any(abs((abs(j)**2).sum(-1)-1) > 1e-10):
        raise ValueError("need unit Jones analyzers")
    width, step, center = [_real(pixel[k], (2,)) for k in
                           ("width_xy_nm", "pitch_xy_nm", "center_xy_nm")]
    if np.any((width <= 0) | (width > step)):
        raise ValueError("need disjoint active rectangles")
    matrices = []
    for i, count in enumerate((nx, ny)):
        cells = xy[0, :, 0] if not i else xy[:, 0, 1]
        points = (np.arange(count)-(count-1)/2)*step[i]+center[i]
        low = np.maximum(cells-pitch/2, points[:, None]-width[i]/2)
        high = np.minimum(cells+pitch/2, points[:, None]+width[i]/2)
        weights = np.maximum(0., high-low)/pitch
        if np.any(weights.sum(1)*pitch < width[i]*(1-1e-10)):
            return None
        matrices.append(weights)
    x, y = matrices
    def read(coherency):
        blocks = np.einsum("ay,yxij,bx->abij", y, coherency, x, optimize=True)
        return np.einsum("abi,abij,abj->ab", j.conj(), blocks, j).real
    return read


def solve(*, lines, faces, sensor_z_nm, pixel, pitch_nm, dt_s, steps, crop_limit_J,
          flight_limit_J, fields=False):
    """Propagate mutually incoherent pulses to a stationary matched detector."""
    z, pitch, dt, crop, limit = _real(
        [sensor_z_nm, pitch_nm, dt_s, crop_limit_J, flight_limit_J], (5,))
    if (type(fields) is not bool or not lines or not faces or type(steps) is not int or steps < 1 or
            min(z, pitch, dt) <= 0 or min(crop, limit) < 0):
        raise ValueError("need lines, faces, positive dimensions and nonnegative budgets")
    _, ny, nx, _, _ = np.shape(lines[0]["drive_sqrt_J"])
    if not ny or not nx:
        raise ValueError("need positive field dimensions")
    xy = _grid(ny, nx, pitch)
    freq2 = sum(f*f for f in np.meshgrid(*[np.fft.fftfreq(n, pitch*1e-6) for n in (nx, ny)]))
    read = _pixels(xy, pitch, pixel)
    tables = []
    for face in faces:
        table = {row["wavelength_nm"]:row for row in face["table"]}
        if len(table) != len(face["table"]):
            raise ValueError("duplicate film wavelength")
        tables.append(table)
    flags, output, seen = set(), [], set()
    total, charge = 0., 0.
    if read is None:
        flags.add("unresolved_pixel_window")
    for line in lines:
        wave, gain = _real([line["wavelength_nm"], line["responsivity_A_W"]], (2,))
        ticks = len(line["drive_sqrt_J"])
        drive = _complex(line["drive_sqrt_J"], (ticks, ny, nx, 2))
        if wave in seen or wave <= 0 or gain < 0 or not 1 <= ticks <= steps:
            raise ValueError("need distinct positive lines, nonnegative gain and resolved drive")
        seen.add(wave)
        source = _power(drive)
        total += source
        result = dict(wavelength_nm=wave, source_J=source)
        output.append(result)
        missing = [i for i, table in enumerate(tables) if wave not in table]
        if missing:
            result.update(missing_faces=missing)
            flags.add("missing_frequency")
            continue
        screens = [_Face(f, table[wave], xy, dt) for f, table in zip(faces, tables)]
        forward, reverse = [], []
        last, sag = 0., 0.
        for face, screen in zip([*faces, dict(z_nm=z)], [*screens, None]):
            here = float(_real(face["z_nm"], ()))
            height = screen.sag if screen else 0.
            if np.min(here+height-last-sag) <= 0:
                raise ValueError("intersecting film reference screens")
            args = (here-last)*1e-6, "vacuum", SimpleNamespace(n=1., n_group=1.), freq2, wave, dt
            forward.append(_Flight(*args))
            reverse.append(_Flight(*args))
            last, sag = here, height
        escape = clipped = rejected = 0.
        zero = np.zeros_like(drive[0])
        rho = np.zeros((ny, nx, 2, 2), complex)
        history = []
        if fields:
            result.update(arrival_sqrt_J=[], layer_tick_J=[])
        for k in range(steps):
            if fields:
                result["layer_tick_J"].append([])
            rejected += forward[0].advance(k, drive[k] if k < ticks else zero)
            for i, screen in enumerate(screens):
                left, right, loss = screen.scatter(forward[i].receive(k, zero),
                                                   reverse[i+1].receive(k, zero))
                if fields:
                    result["layer_tick_J"][-1].append(screen.increment.sum((1, 2)).tolist())
                clipped += loss
                rejected += forward[i+1].advance(k, right)
                if i:
                    rejected += reverse[i].advance(k, left)
                else:
                    escape += _power(left)
            u = forward[-1].receive(k, zero)
            rho += u[..., :, None]*u[..., None, :].conj()
            if fields:
                result["arrival_sqrt_J"].append(_pairs(u))
            history.append(_power(u))
        flight = sum(s.stored() for s in forward+reverse+screens)
        heat = sum(s.heat.sum() for s in screens)
        residual = source-flight-escape-clipped-rejected-heat-sum(history)
        result.update(segments=[link.info for link in forward],
                      faces=[dict(s.info, layer_cell_J=s.heat.tolist()) for s in screens],
                      flight_J=flight, escape_J=escape, clipped_J=clipped, rejected_J=rejected,
                      film_J=heat, sensor_J=sum(history), sensor_tick_J=history, residual_J=residual)
        if abs(residual) > 1e-10*source:
            flags.add("unresolved_gain" if residual < 0 else "unresolved_loss")
        if read is not None:
            charge += gain*read(rho)
    if sum(r.get("flight_J", 0.) for r in output) > limit:
        flags.add("not_caught_by_end")
    if sum(r.get("clipped_J", 0.)+r.get("rejected_J", 0.) for r in output) > crop:
        flags.add("unresolved_crop")
    out = dict(status="unresolved" if flags else "solved", flags=sorted(flags),
               lines=output, source_J=total)
    if not flags:
        out.update(readout=dict(photo_C=charge.tolist()))
    return out


def example():
    drive = np.zeros((2, 3, 5, 2), complex)
    drive[:, 1, 2] = [5e-7, 5e-7j]
    lines = [dict(wavelength_nm=w, drive_sqrt_J=_pairs(drive), responsivity_A_W=g)
             for w, g in [(532., .4), (640., .6)]]
    faces = [dict(z_nm=z, slope_xy=[.001, .0002], center_xy_nm=[dx, 0.], radius_nm=3000.,
                  thickness_nm=[90., 115.], table=[
                      dict(wavelength_nm=532., nk=[[1.9, .03], [1.42, .01]]),
                      dict(wavelength_nm=640., nk=[[1.8, .02], [1.38, .01]])])
             for z, dx in [(3000., 300.), (6500., -250.)]]
    pixel = dict(pitch_xy_nm=[1500., 1000.], width_xy_nm=[1300., 900.], center_xy_nm=[0., 0.],
                 analyzer_xy=_pairs(np.array([[[1., 1j], [1., -1j]]])/np.sqrt(2)))
    return dict(lines=lines, faces=faces, sensor_z_nm=9600., pixel=pixel,
                pitch_nm=900., dt_s=2e-15, steps=320, crop_limit_J=0., flight_limit_J=1e-22)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
