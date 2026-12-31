"""Shallow tilted film screens, delayed returns and radiation work in a laboratory imager."""
import json
import sys

import numpy as np

from . import space_cavity as cavity, space_paths as paths, space_pixel
from .space_guide import _pairs, _real
from .space_relay import _circle, _power


def _films(n, m, layers, sine, wave):
    """Return power-wave r,t for s and tangential p, incident from the first medium."""
    media = [n]+[layer["n"] for layer in layers]+[m]
    thickness = [layer["thickness_nm"] for layer in layers]
    ns = _real(media, (len(media),))
    h = _real(thickness, (len(layers),))
    if np.any(ns <= sine) or np.any(h < 0):
        raise ValueError("need propagating transparent layers and nonnegative thickness")
    kz = np.sqrt(ns**2-sine**2)
    y = np.stack([kz, ns**2/kz], -1)
    r, t = 0., 1.
    for i in reversed(range(len(ns)-1)):
        a = (y[i]-y[i+1])/(y[i]+y[i+1])
        b = 2*np.sqrt(y[i]*y[i+1])/(y[i]+y[i+1])
        p = 1. if i == 0 else np.exp(2j*np.pi*kz[i]*h[i-1]/wave)
        t = p*b*t/(1+a*r)
        r = p*p*(a+r)/(1+a*r)
    return r, t


def _screen(component, key, point, d, frame, xy, medium, index, wave, layers):
    f, hit, normal, center, _, stop, _ = paths._surface(component, key, point, d)
    if f.geometry != "plane":
        raise ValueError("need plane screens")
    # Native transmission checks material orientation and excludes decorated interfaces.
    _, _, _, after = paths._scatter(f, "T", d, frame, normal, medium, index, wave)
    if f.interaction.kind != "refract":
        raise ValueError("supply the film stack over a native bare refractor")
    n, m = index(medium).n, index(after).n
    s = np.cross(d, normal)
    sine = np.linalg.norm(s)
    s = s/sine if sine > 1e-12 else frame[:, 1]
    axes = np.stack([s, np.cross(s, d)])@frame
    sag = -(xy@(normal@frame))/(d@normal)
    delta = hit-center+xy@frame.T+sag[..., None]*d
    mask = np.linalg.norm(delta, axis=-1) > (np.inf if stop is None else stop)
    def operator(v, change):
        phase = np.exp(2j*np.pi*1e6*change*sag/wave)
        return phase[..., None, None]*(axes.T@np.diag(v)@axes)
    rf, tf = _films(n, m, layers, n*sine, wave)
    rb, tb = _films(m, n, layers[::-1], n*sine, wave)
    screen = (mask, operator(tf, n-m), operator(rf, 2*n),
              operator(tb, n-m), operator(rb, -2*m))
    return hit, after, screen, sag


class _Flight:
    """Causal spectral queue with a lossless first-order fractional delay per order."""
    def __init__(self, length, medium, g, freq2, wave, dt):
        k = g.n*1e6/wave
        self.keep = freq2 < k*k
        cosine = np.sqrt(1-freq2[self.keep]/k**2)
        delay = length*g.n_group/(paths.C*cosine)
        ticks = delay/dt
        if length <= 0 or ticks.min() < 1:
            raise ValueError("reduce dt_s to resolve every gap by at least one tick")
        # Keep fractional section near a unit delay when possible to shorten tails.
        whole = np.maximum(1, np.floor(ticks-.5))
        fraction = ticks-whole
        self.a = ((1-fraction)/(1+fraction))[:, None]
        self.b = np.sqrt(1-self.a**2)
        self.phase = np.exp(2j*np.pi*k*length*cosine)[:, None]
        self.groups = [(int(j), whole == j) for j in np.unique(whole)]
        self.state = np.zeros((len(ticks), 2), complex)
        self.queue = {}
        self.info = dict(length_mm=length, medium=medium, order_yx=np.argwhere(self.keep).tolist(),
                         delay_s=delay.tolist(), whole_ticks=whole.tolist(), fraction=fraction.tolist())

    def advance(self, step, field):
        spec = np.fft.fft2(field, axes=(0, 1), norm="ortho")
        x = spec[self.keep]*self.phase
        out = self.a*x+self.b*self.state
        self.state = self.b*x-self.a*self.state
        for ticks, mask in self.groups:
            self.queue.setdefault(step+ticks, np.zeros_like(out))[mask] = out[mask]
        return _power(spec[~self.keep])

    def receive(self, step, zero):
        if step not in self.queue:
            return zero
        spec = np.zeros_like(zero)
        spec[self.keep] = self.queue.pop(step)
        return np.fft.ifft2(spec, axes=(0, 1), norm="ortho")

    def stored(self):
        return _power(self.state)+sum(_power(x) for x in self.queue.values())


def _pixels(energy, temp, pitch, pixel, calibration, gain):
    # Exact overlaps for piecewise constant thermal/optical cells.
    matrices = []
    shape = tuple(pixel["shape_yx"])
    if len(shape) != 2 or any(type(k) is not int or k <= 0 for k in shape):
        raise ValueError("need positive pixel counts")
    width, step, center = [_real(pixel[k], (2,)) for k in
                           ("width_xy_nm", "pitch_xy_nm", "center_xy_nm")]
    if np.any((width <= 0) | (width > step)):
        raise ValueError("need disjoint active rectangles")
    for i in range(2):
        n, count = energy.shape[1-i], shape[1-i]
        cells = (np.arange(n)-(n-1)/2)*pitch
        points = (np.arange(count)-(count-1)/2)*step[i]+center[i]
        low = np.maximum(cells-pitch/2, points[:, None]-width[i]/2)
        high = np.minimum(cells+pitch/2, points[:, None]+width[i]/2)
        matrices.append(np.maximum(0., high-low)/pitch)
    x, y = matrices
    area = y@np.ones_like(temp)@x.T
    if np.any(area*pitch**2 < width.prod()*(1-1e-10)):
        return None
    read = (y@temp@x.T)/area
    charge = gain*y@energy@x.T
    bounds = space_pixel.calibrate(read_K=read, **calibration)
    flags = np.full(shape, None, object)
    flags[charge < np.asarray(bounds["lower_closed_C"], float)] = False
    flags[charge >= np.asarray(bounds["upper_closed_C"], float)] = True
    flags[np.asarray(bounds["inconsistent"])] = None
    return dict(photo_C=charge.tolist(), read_K=read.tolist(), calibration=bounds,
                above=flags.tolist(), active_J=float((y@energy@x.T).sum()))


def solve(*, layers, piston_nm, pixel, calibration, crop_limit_J, **camera):
    """Solve both directions with film stacks aligned to camera['faces'] in source order."""
    (items, sensor, rotation, point, d, frame, medium, xy, radius, freq2, index,
     wave, pitch, dt, gain, limit, _, ref, r, ny, nx, t, drive) = cavity._setup(
         delay_tolerance_s=0., **camera)
    steps, plate, faces = (camera[k] for k in ("steps", "plate", "faces"))
    piston = _real(piston_nm, (steps+1,))
    crop = float(_real(crop_limit_J, ()))
    if crop < 0 or len(layers) != len(faces):
        raise ValueError("need nonnegative crop budget and one stack per face")
    forward, reverse, screens = [], [], []
    sag0 = np.zeros_like(t)
    for i in range(len(faces)+1):
        if i < len(faces):
            component, key = faces[i]
            hit, after, screen, sag = _screen(items[component], key, point, d, frame, xy,
                                              medium, index, wave, layers[i])
            screens.append(screen)
        else:
            dest = sensor.pose.to_pose()
            hit, after, sag = dest.translation, medium, np.zeros_like(t)
            if (medium != sensor.medium or not np.allclose(dest.rotation, rotation, atol=1e-10, rtol=0)
                    or np.linalg.norm((hit-point)@frame) > 1e-10):
                raise ValueError("need axial observation in exit medium")
        length = (hit-point)@d
        if np.min(length+sag-sag0) <= 0:
            raise ValueError("intersecting screens")
        args = length, medium, index(medium), freq2, wave, dt
        forward.append(_Flight(*args))
        reverse.append(_Flight(*args))
        point, medium, sag0 = hit, after, sag
    aperture = _circle(sensor.aperture)
    zero = np.zeros_like(drive[0])
    absorbed = np.zeros_like(t)
    q = v = np.zeros(np.prod(plate["modes_xy"]))
    R = abs(r)**2
    n = index(medium).n
    escaped = clipped = rejected = work = 0.
    history = []
    for step in range(steps):
        rejected += forward[0].advance(step, drive[step] if step < len(drive) else zero)
        for i, (mask, tf, rf, tb, rb) in enumerate(screens):
            a = forward[i].receive(step, zero)
            b = reverse[i+1].receive(step, zero)
            clipped += _power(a[mask])+_power(b[mask])
            a[mask] = b[mask] = 0.
            right = (tf@a[..., None]+rb@b[..., None])[..., 0]
            left = (rf@a[..., None]+tb@b[..., None])[..., 0]
            rejected += forward[i+1].advance(step, right)
            if i:
                rejected += reverse[i].advance(step, left)
            else:
                escaped += _power(left)
        u = forward[-1].receive(step, zero)
        if aperture is not None:
            clipped += _power(u[radius > aperture])
            u[radius > aperture] = 0.
        energy = (abs(u)**2).sum(-1)
        impulse = (1+R)*energy*n/(paths.C*1e-3)
        speed = (piston[step+1]-piston[step])*1e-9/dt
        beta0 = speed*n/(paths.C*1e-3)
        state = cavity.advance(excess_K=t, q_m=q, v_m_s=v, dt_s=dt, pitch_nm=pitch,
                               plate=plate, absorbed_J=(1-R)*energy*(1-beta0),
                               impulse_N_s=impulse, absorbed_fraction=(1-R)/(1+R))
        beta = beta0+np.asarray(state["midpoint_m_s"])*n/(paths.C*1e-3)
        if np.max(abs(beta)) >= .5:
            raise ValueError("unresolved surface speed")
        heat = (1-R)*energy*(1-beta)
        absorbed += heat
        piston_work = impulse.sum()*speed
        work += piston_work+state["pressure_work_J"]
        z = (piston[step]+piston[step+1]+sag+np.asarray(state["sag_nm"]))/2
        phase = np.exp(2j*np.pi*n*z/wave)[..., None]
        reflected = r*u*phase**2*np.sqrt(1-2*beta)[..., None]
        rejected += reverse[-1].advance(step, reflected)
        history.append(dict(state, arrival_sqrt_J=_pairs(u*phase), absorbed_J=heat.sum(),
                            piston_work_J=piston_work, reflected_J=_power(reflected)))
        q, v, t, sag = [np.asarray(state[k]) for k in ("q_m", "v_m_s", "excess_K", "sag_nm")]
        if np.any(t <= -ref):
            return dict(status="unresolved_temperature", history=history)
    flight = sum(link.stored() for link in forward+reverse)
    source = _power(drive)
    residual = source-escaped-clipped-rejected-flight-absorbed.sum()-work
    out = dict(status="solved", segments=[link.info for link in forward], history=history,
               source_J=source, flight_J=flight, escape_J=escaped, clipped_J=clipped,
               rejected_J=rejected, absorbed_J=absorbed.sum(), mechanical_work_J=work,
               residual_J=residual)
    if abs(residual) > 1e-10*source:
        out.update(status="unresolved_gain" if residual < 0 else "unresolved_loss")
    elif flight > limit:
        out.update(status="not_caught_by_end")
    elif clipped+rejected > crop:
        out.update(status="unresolved_crop")
    else:
        result = _pixels(absorbed, t+ref, pitch, pixel, calibration, gain)
        if result is None:
            out.update(status="unresolved_pixel_window")
        else:
            out.update(readout=result)
    return out


def example():
    """Synthetic weakly tilted coated window, vibrating sensor and offset pixels."""
    from os_optics import builders as b
    job = cavity.example()
    job.pop("delay_tolerance_s")
    window = b.window("P", material="G", position=(4., .0004, 0), axis=(1., .0005, .0002),
                      thickness_mm=2., clear_radius_mm=.1)
    job["project"]["components"][1] = window.model_dump(mode="json", by_alias=True)
    steps = 120
    job.update(layers=[[dict(n=1.38, thickness_nm=100.)], [dict(n=1.7, thickness_nm=90.)]],
               steps=steps, dt_s=1.3/paths.C, piston_nm=(.05*np.arange(steps+1)).tolist(),
               crop_limit_J=0., pixel=dict(shape_yx=[2, 3], pitch_xy_nm=[1000, 950],
                                          width_xy_nm=[900, 800], center_xy_nm=[50, 60]))
    shape = (2, 3)
    samples = []
    rng = np.random.default_rng(19)
    for q in np.linspace(12., 100., 17):
        samples.append(dict(temperature_K=np.full(shape, 300.).tolist(),
                            charge_C=np.full(shape, q*1e-15).tolist(),
                            sigma_C=np.full(shape, 3e-15).tolist(),
                            tripped=(q+rng.normal(0., 3., shape) >= 52.).tolist()))
    job.update(calibration=dict(samples=samples, confidence=.95,
                               slope_C_K=np.full(shape, 2e-15).tolist()))
    return job


def spectrum(**options):
    """Stationary spectral camera without the optional Optics project adapter."""
    from .space_spectrum import solve
    return solve(**options)


def spectral_example():
    """Two displaced absorbing stacks and opposite circular analyzers."""
    from .space_spectrum import example
    return example()


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
