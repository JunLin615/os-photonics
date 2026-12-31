"""Independent narrowband scientific imaging through finite, decentered film stacks."""
from collections import deque
import json
import sys
from types import SimpleNamespace

import numpy as np

from .space_local import LocalClock
from .space_inputs import example, registered_example, event_example, local_example
from .space_coated import _Flight, _power
from .space_guide import _complex, _pairs, _real
from .space_paths import C, _grid
from .space_registration import map_heat, state_on_grid, thermal_network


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


class _Intercept:
    """Ballistic angular orders, sampled at ticks, phase at actual intercept."""
    def __init__(self, direction, freq2, wave, dt):
        self.sign = direction
        self.keep = freq2 < (1e6/wave)**2
        cosine = np.sqrt(1-freq2[self.keep]*(wave*1e-6)**2)
        self.speed = C*1e6*dt*cosine
        self.kz = 2*np.pi*cosine/wave
        self.queue, self.origins = {}, {}
        self.state = 0.
        self.info = dict(order_yx=np.argwhere(self.keep).tolist(), medium="vacuum",
                         direction=direction, intercepts=[])
        self.collision = 0.
        self.ambiguous = False

    def advance(self, step, field):
        spec = np.fft.fft2(field, axes=(0, 1), norm="ortho")
        if np.any(spec[self.keep]):
            self.queue[step] = spec[self.keep]
            self.origins[step] = self.origin
        return _power(spec[~self.keep])

    def receive(self, step, zero):
        out = np.zeros((len(self.speed), 2), complex)
        for launch in list(self.queue):
            if launch == step:
                continue
            x = self.queue[launch]
            z = self.origins[launch]
            age = step-launch
            distance = self.sign*(self.target-z)
            live = np.any(x != 0, axis=1)
            if self.jump and np.any(live & (self.sign*(self.prior-z) < age*self.speed)):
                # The packet could already have touched the old surface in
                # the last fractional tick. Do not certify the sampled choice.
                self.ambiguous = True
            hit = (distance <= age*self.speed) & live
            if not hit.any():
                continue
            # A discontinuity that captures the packet is sampled at the cut.
            # Otherwise use the root on the current constant-velocity segment.
            speed = self.sign*self.velocity
            if np.any(self.speed[hit] <= abs(speed)):
                raise ValueError("motion too fast for retained order")
            tau = np.clip((distance-speed*age)/(self.speed[hit]-speed), age-1, age)
            if self.jump:
                tau[:] = age
            conflict = hit & np.any(out != 0, axis=1)
            self.collision += _power(x[conflict])
            value = x[hit]*np.exp(1j*self.kz[hit]*tau*self.speed[hit])[:, None]
            value[conflict[hit]] = 0.
            out[hit] += value
            self.info["intercepts"].append(dict(launch_tick=launch, tick=step,
                order=np.flatnonzero(hit).tolist(), flight_ticks=tau.tolist(),
                state_jump=self.jump, collision_J=_power(x[conflict])))
            x[hit] = 0.
            if not np.any(x):
                del self.queue[launch], self.origins[launch]
        spec = np.zeros_like(zero)
        spec[self.keep] = out
        return np.fft.ifft2(spec, axes=(0, 1), norm="ortho")


class _Delay:
    """Matched half delays on both sides of a passive multiport."""
    def __init__(self, ticks, whole=None):
        self.whole = int(ticks) if whole is None else whole
        frac = ticks-self.whole
        self.a = (1-frac)/(1+frac)
        self.b = np.sqrt(1-self.a**2)
        self.q = deque()
        self.state = 0.

    def __call__(self, x):
        self.q.append(self.a*x+self.b*self.state)
        self.state = self.b*x-self.a*self.state
        return self.q.popleft() if len(self.q) > self.whole else np.zeros_like(x)

    def filter_energy(self):
        return _power(self.state)

    def queued(self):
        return sum(map(_power, self.q))


def _local_operators(face, row, state, slopes=None):
    if slopes is not None:
        if "S_sp" in row:
            raise ValueError("local incidence requires optical constants")
        data, matrices, forms = [], [], []
        for i, j in np.ndindex(slopes.shape[:2]):
            local = {}
            if "temperature_K" in state:
                local = dict(temperature_K=np.asarray(state["temperature_K"])[:, i:i+1, j:j+1])
            d, S, Q = _local_operators(dict(face, slope_xy=slopes[i, j]), row, local)
            data.append(np.asarray(d["delay_sp_s"]).reshape(2))
            matrices.append(S.reshape(2, 2, 2))
            forms.append(Q.reshape(2, -1, 2, 2))
        def grid(values):
            return np.asarray(values).reshape((*slopes.shape[:2], *values[0].shape))
        S, Q = grid(matrices), grid(forms)
        return dict(S_sp=_pairs(S), absorption_sp_layer=_pairs(Q),
                    delay_sp_s=grid(data).tolist()), S, Q
    if not state or "temperature_K" not in state:
        return _operator(face, row)
    if set(row) - {"wavelength_nm", "thermal", "delay_sp_s"} or "thermal" not in row:
        raise ValueError("need thermal table for every line on a temperature grid")
    layers = len(face["thickness_nm"])
    temp = np.asarray(state["temperature_K"])
    table = row["thermal"]
    axis = _real(table["temperature_K"], (len(table["temperature_K"]),))
    if len(axis) < 2 or np.any(np.diff(axis) <= 0) or axis[0] <= 0:
        raise ValueError("need increasing positive temperature axis")
    if np.min(temp) < axis[0] or np.max(temp) > axis[-1]:
        raise ValueError("temperature outside optical table")
    arrays = {}
    for key in ("nk", "dnk_per_nm"):
        if key == "dnk_per_nm" and key not in table:
            continue
        v = _real(table[key], (len(axis), layers, 2))
        if key == "nk" and (np.any(v[..., 0] <= 0) or np.any(v[..., 1] < 0)):
            raise ValueError("need passive thermal table")
        arrays[key] = v.transpose(1, 0, 2)
    # Reuse repeated temperatures across the footprint.
    unique, inv = np.unique(temp.reshape(layers, -1).T, axis=0, return_inverse=True)
    solved = []
    for temperatures in unique:
        local = {k:v for k, v in row.items() if k != "thermal"}
        for key in arrays:
            local[key] = [[np.interp(t, axis, values[:, i]) for i in range(2)]
                          for t, values in zip(temperatures, arrays[key])]
        solved.append(_operator(face, local))
    ids = inv.reshape(temp.shape[1:])
    data = {k:np.asarray([d[k] for d, _, _ in solved])[ids].tolist() for k in solved[0][0]}
    return data, np.asarray([s for _, s, _ in solved])[ids], np.asarray([q for _, _, q in solved])[ids]


class _SpatialDelay:
    """One independent fractional filter per cell with grouped integer queues."""
    def __init__(self, ticks):
        whole = np.floor(ticks)
        self.groups = []
        for i in np.unique(whole):
            mask = whole == i
            self.groups.append((mask, _Delay(ticks[mask, None], int(i))))

    def __call__(self, x):
        y = np.empty_like(x)
        for mask, f in self.groups:
            y[mask] = f(x[mask])
        return y

    def filter_energy(self):
        return sum(f.filter_energy() for _, f in self.groups)

    def queued(self):
        return sum(f.queued() for _, f in self.groups)


class _Screen:
    """Registered geometry and local optical response shared by both clocks."""
    def __init__(self, face, row, xy, state, moving, pitch, beta):
        slope = _real(face["slope_xy"], (2,))
        offset = xy-_real(face["center_xy_nm"], (2,))
        self.sag = offset@slope + state.get("sag_nm", 0.)
        radius = float(_real(face["radius_nm"], ()))
        if radius <= 0:
            raise ValueError("need positive radius")
        self.mask = (offset**2).sum(-1)+(offset@slope)**2 > radius**2
        p = slope/np.linalg.norm(slope) if slope.any() else np.array([1., 0.])
        self.axes = np.array([[-p[1], p[0]], p])
        self.work = self.impulse = self.piston = 0.
        self.beta = beta
        slopes = None
        if moving:
            sag = np.broadcast_to(state.get("sag_nm", 0.), self.sag.shape)
            self.piston = float(sag.mean())
            slopes = np.broadcast_to(slope, xy.shape).copy()
            for dim in (0, 1):
                if sag.shape[dim] > 1:
                    slopes[..., 1-dim] += np.gradient(sag, pitch, axis=dim)
            norm = np.linalg.norm(slopes, axis=-1, keepdims=True)
            p = slopes/np.where(norm == 0, 1., norm)
            p[norm[..., 0] == 0] = [1., 0.]
            self.axes = np.stack((np.stack((-p[..., 1], p[..., 0]), -1), p), -2)
        z = np.exp(2j*np.pi*(self.sag-self.piston)/row["wavelength_nm"])
        self.phase = np.stack((z, z.conj()), -1)[..., None, :]
        self.info, self.S, self.Q = _local_operators(face, row, state, slopes)
        if moving:
            normal = np.concatenate((-slopes, np.ones_like(slopes[..., :1])), axis=-1)
            self.info.update(normal_xyz=(normal/np.linalg.norm(normal, axis=-1, keepdims=True)).tolist(),
                             piston_nm=self.piston)
        if state:
            self.info["state"] = state


class _Face(_Screen):
    def __init__(self, face, row, xy, dt, state, moving, pitch, beta):
        super().__init__(face, row, xy, state, moving, pitch, beta)
        ticks = np.asarray(self.info["delay_sp_s"])/(2*dt)
        delay = _Delay if ticks.ndim == 1 else _SpatialDelay
        self.filters = [[delay(ticks[..., i]) for i in range(2)] for _ in range(2)]
        self.heat = np.zeros((self.Q.shape[-3], *xy.shape[:2]))

    def scatter(self, a, b):
        u = self.axes@np.stack((a, b), -1)*self.phase
        clip = _power(u[self.mask])
        u[self.mask] = 0.
        def delay(i, x):
            return np.stack([f(x[..., k, :]) for k, f in enumerate(self.filters[i])], -2)
        momentum = _power(u[..., 0])-_power(u[..., 1])
        incoming = np.sqrt([1-self.beta, 1+self.beta])
        x = delay(0, u*incoming)
        self.increment = np.einsum("...pi,...plij,...pj->l...", x.conj(), self.Q, x).real
        self.heat += self.increment
        y = delay(1, np.einsum("...pij,...pj->...pi", self.S, x))*self.phase
        y /= incoming[::-1]
        momentum += _power(y[..., 0])-_power(y[..., 1])
        self.impulse += momentum/(C*1e-3)
        self.work += self.beta*momentum
        field = self.axes.swapaxes(-1, -2)@y
        return field[..., 0], field[..., 1], clip


def _storage(forward, reverse, screens):
    flights = forward+reverse
    filters = [f for screen in screens for bank in screen.filters for f in bank]
    return dict(gap_queue_J=sum(_power(x) for link in flights for x in link.queue.values()),
                gap_filter_J=sum(_power(link.state) for link in flights),
                film_queue_J=sum(f.queued() for f in filters),
                film_filter_J=sum(f.filter_energy() for f in filters))


def _schedule(events, steps, faces, local=False):
    if events is None:
        if any("network" in f for f in faces):
            raise ValueError("supply events for thermal feedback")
        events = [dict(stop_tick=steps)]
    start = 0
    for event in events:
        stop = event["stop_tick"]
        states = event.get("states", [None]*len(faces))
        if (set(event)-{"states", "stop_tick", "velocity_m_s"}
                or type(stop) not in ((int, float) if local else (int,))
                or not start < stop <= steps or len(states) != len(faces)):
            raise ValueError("need increasing event stops and one state per face")
        for face, state in zip(faces, states):
            if state is not None and ("network" in face or not state):
                raise ValueError("cannot reset thermal feedback or supply an empty state")
        yield start, stop, states, event.get("velocity_m_s")
        start = stop
    if start != steps:
        raise ValueError("events must cover all steps")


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
          flight_limit_J, fields=False, heat_windows_s=None, events=None, cross_links=(),
          moving=False, local=False):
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
    def windows(data, dims):
        if data is None:
            return None
        w = _real(data, (len(data), *dims, 2))
        # Permit one unit of rounding when the final time is given as a decimal.
        end = steps*dt
        w[w == np.nextafter(end, np.inf)] = end
        if (not len(w) or np.any(w[..., 0] < 0) or np.any(w[..., 1] > steps*dt)
                or np.any(w[..., 0] >= w[..., 1])):
            raise ValueError("need positive windows inside the simulated clock")
        return w

    def fraction(w, k):
        return np.maximum(0., np.minimum(w[..., 1]/dt, k+1)-np.maximum(w[..., 0]/dt, k))

    gates = windows(pixel.get("windows_s"), np.shape(pixel["analyzer_xy"])[:2])
    heat_windows = windows(heat_windows_s, ())
    frames = 0.
    if type(local) is not bool or (local and not moving):
        raise ValueError("local impulses require moving")
    schedule = list(_schedule(events, steps, faces, local))
    if type(moving) is not bool or (moving or cross_links) and events is None:
        raise ValueError("moving or cross_links requires events")
    position = np.array([float(_real(f["z_nm"], ())) for f in faces])
    raw = [f.get("state") for f in faces]
    for face, state in zip(faces, raw):
        if "network" in face and (not state or "temperature_K" not in state):
            raise ValueError("feedback requires an initial temperature grid")
    active = []
    event_log = []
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
        if wave in seen or wave <= 0 or gain < 0 or (ticks < 1 or (not local and ticks > steps)):
            raise ValueError("need distinct positive lines, nonnegative gain and resolved drive")
        if not local and "launch_ticks" in line:
            raise ValueError("launch_ticks requires local impulses")
        launch = _real(line.get("launch_ticks", np.arange(ticks)), (ticks,))
        if launch[0] < 0 or launch[-1] >= steps or np.any(np.diff(launch) <= 0):
            raise ValueError("need increasing launch ticks inside the clock")
        seen.add(wave)
        source = _power(drive)
        total += source
        result = dict(wavelength_nm=wave, source_J=source)
        output.append(result)
        missing = [i for i, table in enumerate(tables) if wave not in table]
        if missing:
            result.update(missing_faces=missing)
            flags.add("missing_frequency")
        if not missing:
            active.append(SimpleNamespace(wave=wave, gain=gain, drive=drive, launch=launch,
                                          result=result, history=[], escape=0., clipped=0.,
                                          rejected=0., work=0., collisions=0., rho=np.zeros((ny, nx, 2, 2), complex)))
    zero = np.zeros((ny, nx, 2), complex)
    for start, stop, overrides, speed in schedule:
        if speed is not None and not moving:
            raise ValueError("velocity_m_s requires moving")
        v = np.zeros(len(faces)) if speed is None else _real(speed, (len(faces),))
        beta = v/(C*1e-3)
        if np.any(abs(beta) >= 1):
            raise ValueError("need subluminal motion")
        shifts = np.r_[0., v*1e9*dt, 0.]
        raw = [prev if override is None else override for prev, override in zip(raw, overrides)]
        states = [state_on_grid((ny, nx), pitch, len(f["thickness_nm"]), **r)
                  if r is not None else {} for f, r in zip(faces, raw)]
        uncovered = [dict(face=i, **state) for i, state in enumerate(states)
                     if set(state) == {"coverage"}]
        if uncovered:
            flags.add("unresolved_state_window")
            for result in output:
                result.update(uncovered_faces=uncovered, stopped_tick=start)
            active.clear()
            break
        deposits = [np.zeros((len(f["thickness_nm"]), ny, nx)) for f in faces]
        for run in active:
            wave, gain, drive, result = run.wave, run.gain, run.drive, run.result
            ticks = len(drive)
            screens = [_Face(f, table[wave], xy, dt, state, moving, pitch, b)
                       for f, table, state, b in zip(faces, tables, states, beta)]
            if start:
                for old, screen in zip(run.screens, screens):
                    if old.info["delay_sp_s"] != screen.info["delay_sp_s"]:
                        raise ValueError("events require fixed film delays, give delay_sp_s")
                    screen.filters = old.filters
            if heat_windows is not None:
                for screen in screens:
                    screen.gated = np.zeros((len(heat_windows), *screen.heat.shape))
            history, rho = run.history, run.rho
            if local:
                if not start:
                    run.clock = LocalClock(run, steps, dt, len(screens), fields)
                    run.forward, run.reverse = run.clock.forward, run.clock.reverse
                pulse = run.clock.advance(run, screens, start, stop, position, shifts, z,
                                          gates, read, heat_windows, flags)
                escape, clipped, rejected = pulse.escape, pulse.clipped, 0.
                storage = pulse.storage
                frames += pulse.frames
            else:
                forward, reverse = [], []
                last, sag = 0., 0.
                for face, screen in zip([*faces, dict(z_nm=z)], [*screens, None]):
                    here = float(_real(face["z_nm"], ()))
                    height = screen.sag if screen else 0.
                    if not moving and np.min(here+height-last-sag) <= 0:
                        raise ValueError("intersecting film reference screens")
                    if moving and not start:
                        forward.append(_Intercept(1, freq2, wave, dt))
                        reverse.append(_Intercept(-1, freq2, wave, dt))
                    elif not start:
                        args = (here-last)*1e-6, "vacuum", SimpleNamespace(n=1., n_group=1.), freq2, wave, dt
                        forward.append(_Flight(*args))
                        reverse.append(_Flight(*args))
                    last, sag = here, height
                if moving:
                    centers = np.r_[0., position+[s.piston for s in screens], z]
                if start:
                    forward, reverse = run.forward, run.reverse
                run.forward, run.reverse = forward, reverse
                escape = clipped = rejected = 0.
                if fields and not start:
                    result.update(arrival_sqrt_J=[], layer_tick_J=[])
                for k in range(start, stop):
                    if fields:
                        result["layer_tick_J"].append([])
                    if moving:
                        plane = centers+(k-start)*shifts
                        surface = [0., *[s.sag-s.piston for s in screens], 0.]
                        for j, (fw, rv) in enumerate(zip(forward, reverse)):
                            if (plane[j+1]-plane[j] < dt*C*1e6 or
                                    np.min(plane[j+1]-plane[j]+surface[j+1]-surface[j]) <= 0):
                                raise ValueError("intersecting or unresolved moving gap")
                            for link in (fw, rv):
                                a, b = (j, j+1) if link is fw else (j+1, j)
                                link.origin = float(plane[a])
                                link.target = float(plane[b])
                                cut = start and k == start
                                link.velocity = float(run.shifts[b] if cut else shifts[b])
                                link.prior = float(run.end[b]) if cut else link.target
                                link.jump = link.prior != link.target
                    rejected += forward[0].advance(k, drive[k] if k < ticks else zero)
                    for i, screen in enumerate(screens):
                        left, right, loss = screen.scatter(forward[i].receive(k, zero),
                                                           reverse[i+1].receive(k, zero))
                        if fields:
                            result["layer_tick_J"][-1].append(screen.increment.sum((1, 2)).tolist())
                        if heat_windows is not None:
                            screen.gated += fraction(heat_windows, k)[:, None, None, None]*screen.increment
                        clipped += loss
                        rejected += forward[i+1].advance(k, right)
                        if i:
                            rejected += reverse[i].advance(k, left)
                        else:
                            escape += _power(left)
                    u = forward[-1].receive(k, zero)
                    instant = u[..., :, None]*u[..., None, :].conj()
                    rho += instant
                    if gates is not None and read is not None:
                        frames += gain*fraction(gates, k)*read(instant)
                    if fields:
                        result["arrival_sqrt_J"].append(_pairs(u))
                    history.append(_power(u))
                if moving:
                    run.end = np.r_[0., position+shifts[1:-1]*(stop-start)
                                    +[s.piston for s in screens], z]
                    run.shifts = shifts
                    if any(link.ambiguous for link in forward+reverse):
                        flags.add("unresolved_state_crossing")
                storage = _storage(forward, reverse, screens)
            for i, screen in enumerate(screens):
                deposits[i] += screen.heat
            if events is not None:
                absorbed = sum(s.heat.sum() for s in screens)
                if local:
                    arrived, incoming = pulse.arrived, pulse.incoming
                else:
                    arrived = sum(history[start:stop])
                    incoming = _power(drive[start:stop])
                before = sum(run.storage.values()) if start else 0.
                work = sum(s.work for s in screens)
                if local:
                    collision = pulse.collision
                else:
                    collision = sum(link.collision for link in forward+reverse) if moving else 0.
                if collision and not local:
                    flags.add("unresolved_order_collision")
                    for link in forward+reverse:
                        link.collision = 0.
                run.work += work
                run.collisions += collision
                residual = (incoming+before-work-collision-sum(storage.values())-escape-clipped
                            -rejected-absorbed-arrived)
                result.setdefault("events", []).append(dict(
                    start_tick=start, stop_tick=stop, source_J=incoming, initial_flight_J=before,
                    storage=storage, mechanical_J=work, collision_J=collision, sensor_J=arrived, escape_J=escape, clipped_J=clipped,
                    rejected_J=rejected, film_J=absorbed, residual_J=residual,
                    faces=[dict(s.info, layer_cell_J=s.heat.tolist(), impulse_N_s=s.impulse,
                                mechanical_J=s.work, velocity_m_s=speed_i, z_nm=pos)
                           for s, speed_i, pos in zip(screens, v, position)]))
                if abs(residual) > 1e-10*(before+incoming):
                    flags.add("unresolved_gain" if residual < 0 else "unresolved_loss")
            if start:
                for old, screen in zip(run.screens, screens):
                    screen.heat += old.heat
                    if heat_windows is not None:
                        screen.gated += old.gated
            run.screens, run.storage = screens, storage
            run.escape += escape
            run.clipped += clipped
            run.rejected += rejected
        if events is not None:
            position += shifts[1:-1]*(stop-start)
            nodes = [dict(face=i, state=raw[i], layer_cell_J=deposits[i], network=f["network"])
                     for i, f in enumerate(faces) if "network" in f]
            update = dict(thermal=[], cross_link_J=[])
            if active and (nodes or cross_links):
                update = thermal_network(nodes=nodes, cross_links=cross_links,
                                         pitch_nm=pitch, duration_s=(stop-start)*dt)
                for item in update["thermal"]:
                    raw[item["face"]] = item["state"]
            event_log.append(dict(start_tick=start, stop_tick=stop, **update))
    for run in active:
        result, screens, forward = run.result, run.screens, run.forward
        gain, rho, history = run.gain, run.rho, run.history
        escape, clipped, rejected = run.escape, run.clipped, run.rejected
        source = result["source_J"]
        flight = sum(run.storage.values())
        heat = sum(s.heat.sum() for s in screens)
        residual = source-run.work-run.collisions-flight-escape-clipped-rejected-heat-sum(history)
        if moving:
            result.update(reverse_segments=[link.info for link in run.reverse],
                          collision_J=run.collisions, mechanical_J=run.work)
        result.update(segments=[link.info for link in forward],
                      faces=[dict(s.info, layer_cell_J=s.heat.tolist()) for s in screens],
                      storage=run.storage, flight_J=flight, escape_J=escape, clipped_J=clipped, rejected_J=rejected,
                      film_J=heat, sensor_J=sum(history), sensor_tick_J=history, residual_J=residual)
        for face, screen, info in zip(faces, screens, result["faces"]):
            grid = face.get("heat_grid")
            if grid is not None:
                info["heat"] = map_heat(layer_cell_J=screen.heat, pitch_nm=pitch,
                                        duration_s=steps*dt, **grid)
                if np.min(info["heat"]["source_coverage"]) < 1-1e-10:
                    flags.add("unresolved_heat_window")
            if heat_windows is not None:
                info["heat_windows"] = []
                for (a, b), energy in zip(heat_windows, screen.gated):
                    frame = dict(window_s=[a, b], layer_cell_J=energy.tolist())
                    if grid is not None:
                        frame["heat"] = map_heat(layer_cell_J=energy, pitch_nm=pitch,
                                                 duration_s=b-a, **grid)
                    info["heat_windows"].append(frame)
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
    if events is not None:
        out["events"] = event_log
    if not flags:
        out.update(readout=dict(photo_C=charge.tolist()))
        if gates is not None:
            out["readout"].update(windows_s=gates.tolist(), frame_photo_C=frames.tolist())
    return out


if __name__ == "__main__":
    factory = {"--example":example, "--local-example":local_example,
               "--event-example":event_example, "--registered-example":registered_example}
    if len(sys.argv) == 2 and sys.argv[1] in factory:
        result = factory[sys.argv[1]]()
    else:
        result = solve(**json.load(sys.stdin))
    print(json.dumps(result, allow_nan=False))
