"""Coherent two-way scientific camera and dynamic simply supported sensor."""
import json
import sys
from functools import lru_cache

import numpy as np

from . import space_paths as paths
from .space_guide import _complex, _pairs, _real
from .space_relay import _circle, _power


def advance(*, excess_K, q_m, v_m_s, absorbed_J, dt_s, pitch_nm, plate,
            impulse_N_s=None, absorbed_fraction=0.):
    """Midpoint plate motion with cellwise work returned to the thermal ledger."""
    ny, nx = np.shape(excess_K)
    mx, my = plate["modes_xy"]
    if any(type(i) is not int or i < 1 for i in (mx, my)) or mx > nx or my > ny:
        raise ValueError("need resolved positive modal counts")
    dt, p = _real([dt_s, pitch_nm], (2,))
    p *= 1e-9
    rho, D, gamma, k, cap, sheet, leak = _real([plate[key] for key in
        ("kg_m2", "rigidity_N_m", "damping_per_s", "curvature_per_m_K",
         "cell_J_K", "sheet_W_K", "bath_W_K")], (7,))
    if min(dt, p, rho, D, cap) <= 0 or min(gamma, sheet, leak) < 0 or dt*4*sheet > cap:
        raise ValueError("invalid plate parameters or unstable explicit sheet step")
    t = _real(excess_K, (ny, nx))
    heat = _real(absorbed_J, t.shape)
    if np.any(heat < 0):
        raise ValueError("negative absorbed energy")
    q, v = [_real(a, (my*mx,)) for a in (q_m, v_m_s)]
    length = np.array([nx, ny])*p
    f = np.stack(np.meshgrid(np.arange(1, mx+1), np.arange(1, my+1)), -1)
    f = np.pi*f.reshape(-1, 2)/length
    k2 = (f*f).sum(axis=1)
    x = paths._grid(ny, nx, p).reshape(-1, 2)+length/2
    modes = np.sin(x[:, None]*f).prod(-1)
    avg = modes*np.sinc(p*f/(2*np.pi)).prod(-1)
    mass = rho*length.prod()/4
    spring = D*k2**2*length.prod()/4
    # Frozen thermal bending moment. Each pixel contributes a modal force.
    force = (t.ravel()[:, None]*avg)*(p*p*D*k*k2)
    impulse = np.zeros_like(t) if impulse_N_s is None else _real(impulse_N_s, t.shape)
    if not 0 <= absorbed_fraction <= 1 or np.any(impulse < 0):
        raise ValueError("need forward pressure impulse and absorbed work fraction")
    kick = impulse.ravel()@modes
    vm = (mass*v+(dt*(force.sum(0)-spring*q)+kick)/2)/(mass*(1+dt*gamma/2)+spring*dt**2/4)
    dq = dt*vm
    speed = (modes@vm).reshape(t.shape)
    pressure = impulse*speed
    heat = heat-pressure*absorbed_fraction
    work = (force@dq).reshape(t.shape)
    loss = mass*gamma*dt*(vm@vm)
    a = np.pad(t, 1, mode="edge")
    lap = a[:-2, 1:-1]+a[2:, 1:-1]+a[1:-1, :-2]+a[1:-1, 2:]-4*t
    temp = (cap*t+heat+dt*sheet*lap-work)/(cap+dt*leak)
    bath = dt*leak*temp.sum()
    def energy(x, u):
        return (spring@(x*x)+mass*(u@u))/2
    E = energy(q+dq, 2*vm-v)
    delta = E-energy(q, v)
    result = dict(q_m=(q+dq).tolist(), v_m_s=(2*vm-v).tolist(), excess_K=temp.tolist(),
                sag_nm=((modes@(q+dq)).reshape(t.shape)*1e9).tolist(),
                mechanical_J=E, bending_work_J=work.sum(), damping_J=loss, bath_J=bath,
                mechanical_residual_J=delta+loss-work.sum()-pressure.sum(),
                residual_J=cap*(temp-t).sum()+bath+delta+loss-heat.sum()-pressure.sum())
    if impulse_N_s is not None:
        result.update(midpoint_m_s=speed.tolist(), pressure_work_J=pressure.sum())
    return result


def _setup(*, project, source, observation, faces, wavelength_nm, pitch_nm, drive_sqrt_J,
          dt_s, steps, plate, reflection, responsivity_A_W, flight_limit_J,
          delay_tolerance_s, initial_K, ambient_K):
    """Propagate a clocked Jones envelope through an ordered coaxial lens train."""
    from os_optics.config import NumericalConfig
    from os_optics.contracts import ProjectSnapshot
    from os_optics.optics.materials.library import BUILTIN_MATERIALS
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.optics.materials.index import build_evaluator
    from os_optics.contracts.materials import GRADIENT_MEDIA, UniaxialMaterial

    model = ProjectSnapshot.model_validate(project)
    cfg = NumericalConfig()
    items = {c.instance_id: c for c in model.components}
    beam = items[source]
    sensor, = [o for o in model.observations if o.observation_id == observation]
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *model.materials)}
    wave, pitch, dt, gain, limit, tol, ref = _real(
        [wavelength_nm, pitch_nm, dt_s, responsivity_A_W, flight_limit_J,
         delay_tolerance_s, ambient_K], (7,))
    r = complex(_complex(reflection, ()))
    ny, nx = np.shape(initial_K)
    t = _real(initial_K, (ny, nx))-ref
    drive = _complex(drive_sqrt_J, (len(drive_sqrt_J), ny, nx, 2))
    if (min(wave, pitch, dt, ref, ny, nx, len(drive)) <= 0 or min(gain, limit, tol) < 0
            or type(steps) is not int or steps < len(drive) or not faces or abs(r) > 1
            or not beam.source or beam.source.wavelength_nm != wave or np.any(t <= -ref)
            or sensor.device_id is not None or sensor.detection or sensor.acceptance_half_angle_deg is not None):
        raise ValueError("need passive resolved camera, matched source and standalone observation")
    pose = beam.pose.to_pose()
    local = beam.source.local_pose.to_pose()
    rotation = pose.rotation@local.rotation
    point = pose.translation+pose.rotation@local.translation
    d, frame = rotation[:, 2], rotation[:, :2]
    medium = beam.source.medium
    xy = paths._grid(ny, nx, pitch*1e-6)
    radius = np.linalg.norm(xy, axis=-1)
    freq2 = sum(f*f for f in np.meshgrid(*[np.fft.fftfreq(n, pitch*1e-6) for n in (nx, ny)]))

    @lru_cache(None)
    def index(name):
        m = materials[name]
        if isinstance(m, GRADIENT_MEDIA) or isinstance(m, UniaxialMaterial):
            raise ValueError("need homogeneous isotropic material")
        g = group_dispersion(m, wave, cfg)
        ev = build_evaluator(m, cfg)
        if (g is None or not g.n_group or g.n_group <= 0 or ev.absorption_at(wave)
                or ev.scattering_per_mm):
            raise ValueError("need transparent media with group index")
        return g

    return (items, sensor, rotation, point, d, frame, medium, xy, radius, freq2, index,
            wave, pitch, dt, gain, limit, tol, ref, r, ny, nx, t, drive)


def solve(*, project, source, observation, faces, wavelength_nm, pitch_nm, drive_sqrt_J,
          dt_s, steps, plate, reflection, responsivity_A_W, flight_limit_J,
          delay_tolerance_s, initial_K, ambient_K):
    """Propagate a clocked Jones envelope through an ordered coaxial lens train."""
    (items, sensor, rotation, point, d, frame, medium, xy, radius, freq2, index,
     wave, pitch, dt, gain, limit, tol, ref, r, ny, nx, t, drive) = _setup(**locals())
    segments, screens = [], []

    def segment(hit):
        length = (hit-point)@d
        if length <= 0 or np.linalg.norm((hit-point)@frame) > 1e-10:
            raise ValueError("need ordered coaxial faces")
        g = index(medium)
        delay = length*g.n_group/paths.C
        ticks = max(1, round(delay/dt))
        k2 = (g.n*1e6/wave)**2
        prop = np.where(freq2 < k2, np.exp(2j*np.pi*length*np.sqrt(np.maximum(k2-freq2, 0))), 0.)
        segments.append((ticks, prop, dict(length_mm=length, medium=medium, ticks=ticks,
                                          delay_s=delay, error_s=ticks*dt-delay)))

    for key, fid in faces:
        face, hit, normal, _, _, aperture, curvature = paths._surface(items[key], fid, point, d)
        if face.interaction.kind != "refract" or np.linalg.norm(normal@frame) > 1e-10:
            raise ValueError("need coaxial uncoated refractors")
        segment(hit)
        def column(direction, before):
            for op in ("T", "R"):
                out, _, j, after = paths._scatter(face, op, direction, frame, normal, before, index, wave)
                change = (index(before).n*direction-index(after).n*out)@normal
                sag = -.5*curvature*radius**2
                yield np.exp(2j*np.pi*1e6*change*sag/wave)[..., None, None]*j, after
        (tf, after), (rf, _) = column(d, medium)
        (tb, _), (rb, _) = column(-d, after)
        screens.append((aperture, tf, rf, tb, rb))
        point, medium = hit, after
    dest = sensor.pose.to_pose()
    if medium != sensor.medium or not np.allclose(dest.rotation, rotation, atol=1e-10, rtol=0):
        raise ValueError("need co-oriented sensor in exit medium")
    segment(dest.translation)
    info = [s[2] for s in segments]
    if any(abs(s["error_s"]) > tol for s in info):
        return dict(status="unresolved_delay", segments=info)
    aperture = _circle(sensor.aperture)
    queued = {}
    rejected = clipped = escaped = 0.
    absorbed = np.zeros_like(t)
    history = []
    m, n = plate["modes_xy"]
    if any(type(i) is not int or i < 1 for i in (m, n)) or m > nx or n > ny:
        raise ValueError("need resolved positive modal counts")
    q = v = np.zeros(m*n)
    sag = np.zeros_like(t)
    N = len(faces)

    def send(i, sign, field):
        nonlocal rejected, escaped
        if i == 0 and sign == -1:
            escaped += _power(field)
            return
        ticks, prop, _ = segments[i]
        spec = np.fft.fft2(field, axes=(0, 1), norm="ortho")
        rejected += _power(spec[prop == 0])
        packet = np.fft.ifft2(spec*prop[..., None], axes=(0, 1), norm="ortho")
        queued.setdefault(step+ticks, {})[(i if sign == 1 else i-1, sign)] = packet

    zero = np.zeros_like(drive[0])
    for step in range(steps):
        if step < len(drive):
            send(0, 1, drive[step])
        inbox = queued.pop(step, {})
        for i in sorted({k for k, _ in inbox if k < N}):
            stop, tf, rf, tb, rb = screens[i]
            a, b = inbox.get((i, 1), zero), inbox.get((i, -1), zero)
            if stop is not None:
                mask = radius > stop
                clipped += _power(a[mask])+_power(b[mask])
                a, b = np.where(mask[..., None], 0, a), np.where(mask[..., None], 0, b)
            send(i+1, 1, (tf@a[..., None]+rb@b[..., None])[..., 0])
            send(i, -1, (rf@a[..., None]+tb@b[..., None])[..., 0])
        u = inbox.get((N, 1), zero)
        if aperture is not None:
            clipped += _power(u[radius > aperture])
            u = np.where((radius > aperture)[..., None], 0, u)
        phase = np.exp(2j*np.pi*index(medium).n*sag/wave)[..., None]
        if (N, 1) in inbox and r:
            send(N, -1, r*u*phase**2)
        heat = (1-abs(r)**2)*(abs(u)**2).sum(-1)
        absorbed += heat
        state = advance(excess_K=t, q_m=q, v_m_s=v, absorbed_J=heat, dt_s=dt,
                        pitch_nm=pitch, plate=plate)
        history.append(dict(state, arrival_sqrt_J=_pairs(u*phase), absorbed_J=heat.sum()))
        q, v, t, sag = [np.asarray(state[k]) for k in ("q_m", "v_m_s", "excess_K", "sag_nm")]
        if np.any(t <= -ref):
            return dict(status="unresolved_temperature", history=history)
    flight = sum(_power(f) for packets in queued.values() for f in packets.values())
    source_J = _power(drive)
    residual = source_J-flight-escaped-rejected-clipped-absorbed.sum()
    result = dict(status="solved", segments=info, history=history, source_J=source_J,
                  flight_J=flight, escape_J=escaped, rejected_J=rejected, clipped_J=clipped,
                  absorbed_J=absorbed.sum(), residual_J=residual)
    if residual < -1e-10*source_J:
        result.update(status="unresolved_gain")
    elif residual > 1e-10*source_J:
        result.update(status="unresolved_loss")
    elif flight > limit:
        result.update(status="not_caught_by_end")
    else:
        result.update(readout=dict(photo_C=(gain*absorbed).tolist()))
    return result


def example():
    """Synthetic scientific imager with a plane window and a reflecting sensor."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot
    from os_optics.contracts.materials import ConstantIndexMaterial
    glass = ConstantIndexMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                                  refractive_index=1.5, absorption_coefficient_per_mm=0.)
    source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    window = b.window("P", material="G", position=(4., 0, 0), thickness_mm=2., clear_radius_mm=.1)
    sensor = b.observation_plane("D", position=(8., 0, 0), normal=(1, 0, 0))
    model = ProjectSnapshot(components=(source, window), observations=(sensor,), materials=(glass,))
    drive = np.zeros((12, 3, 5, 2))
    drive[:, 1, 2, 0] = np.sqrt(2e-12/12)
    plate = dict(modes_xy=[3, 2], kg_m2=.001, rigidity_N_m=1e-11, damping_per_s=1e8,
                 curvature_per_m_K=2000., cell_J_K=1e-13, sheet_W_K=1e-6, bath_W_K=1e-7)
    return dict(project=model.model_dump(mode="json", by_alias=True), source="A", observation="D",
                wavelength_nm=600, pitch_nm=750, faces=[["P", "front"], ["P", "back"]],
                drive_sqrt_J=_pairs(drive), dt_s=3/paths.C, steps=100, plate=plate,
                reflection=[-.4, 0], responsivity_A_W=.5, flight_limit_J=1e-25,
                delay_tolerance_s=1e-16, initial_K=np.full((3, 5), 300.).tolist(), ambient_K=300.)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
