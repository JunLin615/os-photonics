"""Time-resolved coherent camera with transverse native shutters and rigid sensor rotation."""
from dataclasses import dataclass
import json
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from . import space_paths as paths
from .space_guide import _real, _complex, _unit, _pairs


@dataclass(frozen=True)
class _Nodes:
    xy_mm: np.ndarray
    weight: np.ndarray
    times_s: np.ndarray
    sag_mm: np.ndarray
    rim_mm: float
    gradient: np.ndarray = None


def _crossings(xy, radius, offsets, times, delay):
    """Times in the source clock when a transverse disk changes node membership."""
    for t, end, p, q in zip(times, times[1:], offsets, offsets[1:]):
        v = q-p
        if v@v == 0:
            continue
        r = xy-p
        closest = (r@v)/(v@v)
        dist = r-closest[..., None]*v
        square = (radius**2-(dist*dist).sum(axis=-1))/(v@v)
        h = np.sqrt(np.maximum(0., square))
        for u in (closest-h, closest+h):
            for f in u[(square > 0) & (u > 0) & (u < 1)]:
                yield t+(end-t)*f-delay


def _plan(ray, masks, motions, times, grid, branch, speed, pose, offsets, cfg, rim=0.):
    """Prescribed optical legs, inserting a fresh retarded shutter visit on each."""
    from os_optics.optics.surfaces.geometry import support_of

    state = paths._trace(branch=[], **ray)
    elapsed = 0.
    route, breaks = [], set()
    for step in [*branch, None]:
        point, d, medium, _, frame = state[:5]
        if step is None:
            z = (pose.translation-point+offsets)@d
            margin = max(rim, np.linalg.norm(grid, axis=-1).max())
            near, far = z.min()-margin, z.max()+margin
        else:
            state = paths._trace(branch=[step], previous=state, **ray)
            near = far = (state[0]-point)@d
        visits = []
        for face in masks:
            ap = support_of(face)
            shifts = motions[face.owner_id]
            if (face.geometry != "plane" or face.interaction.kind != "absorber"
                    or ap.shape != "circle" or ap.obstruction or ap.holes or ap.offset_u or ap.offset_v
                    or np.linalg.norm(np.cross(face.normal, d)) > 1e-12
                    or np.any(abs(shifts@d) > 1e-14)):
                raise ValueError("need centered circular opaque shutters moving transverse to all legs")
            depth = (face.origin-point)@d
            eps = cfg.ray_min_advance_mm
            if depth < -eps or depth > far+eps:
                continue
            if depth <= eps or depth >= near-eps:
                return None, dict(surface=face.surface_id, depth_mm=depth, end_mm=[near, far])
            delay = elapsed+depth/speed(medium)
            xy = grid+(point-face.origin)@frame
            radius = ap.p1+cfg.aperture_edge_tol_mm
            breaks.update(_crossings(xy, radius, shifts@frame, times, delay))
            breaks.update(times-delay)
            visits.append((depth, face.surface_id, delay, xy, radius, frame))
        visits.sort(key=lambda item: item[0])
        for i, (depth, name, delay, xy, radius, basis) in enumerate(visits):
            if i and depth-visits[i-1][0] <= cfg.ray_min_advance_mm:
                return None, dict(surface=name, depth_mm=depth)
            c = next(f.owner_id for f in masks if f.surface_id == name)
            route.append(([c, name[len(c)+1:], "M"], delay, xy, radius, basis))
        if step is not None:
            route.append((step, None, None, None, None))
            elapsed += state[-1][-1]["delay_s"]
    return (route, breaks, state), None


def _trace(ray, route, motions, times, now):
    state = paths._trace(branch=[], **ray)
    visits = []
    for step, delay, xy, radius, basis in route:
        model = ray["project"]
        if delay is not None:
            c = step[0]
            if now+delay > times[-1]:
                return None, visits
            shift = np.array([np.interp(now+delay, times, v) for v in motions[c].T])
            hit = bool((np.linalg.norm(xy-shift@basis, axis=-1) <= radius).any())
            visits.append(dict(mask=c, time_s=now+delay, shift_mm=shift.tolist(), hit=hit, heat_J=0.))
            if not hit:
                continue
            moved = model.model_dump(mode="json", by_alias=True)
            p = next(item["pose"] for item in moved["components"] if item["instance_id"] == c)
            p["position_mm"] = (p["position_mm"]+shift).tolist()
            model = moved
        state = paths._trace(branch=[step], previous=state, **dict(ray, project=model))
        if delay is not None:
            visits[-1]["heat_J"] = state[-1][-1]["clipped_W"]
    return state, visits


def _receive(state, start, stop, pose, grid, active, motion, speed, pitch, k, nodes=None):
    point, d, _, field, frame, _, path = state
    times, offsets, axis, angles = motion
    delay = sum(e["delay_s"] for e in path)
    data = dict(status="arrived")
    rise = 0.
    size = np.linalg.norm(grid, axis=-1).max()
    if nodes is not None:
        grid, weight, size = nodes.xy_mm, nodes.weight, nodes.rim_mm
        clock, sag = nodes.times_s, nodes.sag_mm
        active = weight > 0
        rise = (np.abs(np.diff(sag, axis=0)).max(axis=(1, 2))/np.diff(clock)).max()
    # A sufficient condition for a unique forward root, including the rim.
    if np.any(np.diff(offsets, axis=0)@d+size*abs(np.diff(angles)) >= (speed-rise)*np.diff(times)):
        return dict(status="unresolved_crossing")

    def coordinates(t, i):
        axes = Rotation.from_rotvec(axis*np.interp(t, times, angles)).as_matrix()@pose.rotation
        shift = np.array([np.interp(t, times, a) for a in offsets.T])
        delta = pose.translation-point+shift+axes[:, :2]@grid[i]
        if nodes is not None:
            delta += axes[:, 2]*np.interp(t, clock, sag[:, i[0], i[1]])
        return delta, axes

    clocks = np.full((*grid.shape[:2], 3), np.nan)
    out = np.zeros(grid.shape, complex)
    errors, lost, alias = [], [], []
    for i in np.ndindex(grid.shape[:2]):
        for m, t0 in enumerate([start, (start+stop)/2, stop]):
            launch = t0+delay
            def residual(t):
                return (t-launch)*speed-coordinates(t, i)[0]@d
            if launch >= times[-1] or residual(times[-1]) < 0:
                data["status"] = "not_caught_by_end"
                continue
            if residual(launch) >= 0:
                return dict(status="unresolved_spacing")
            root = brentq(residual, launch, times[-1], xtol=1e-300)
            clocks[i][m] = root
            errors.append(abs(residual(root))/speed)
            if m == 1 and active[i]:
                delta, axes = coordinates(root, i)
                area = 1.
                if nodes is not None and nodes.gradient is not None:
                    gx, gy = [np.interp(root, clock, a)
                              for a in nodes.gradient[:, i[0], i[1]].T]
                    area = np.sqrt(1+gx*gx+gy*gy)
                    normal = np.array([-gx, -gy, 1.])/area
                    u = np.array([1., 0., gx])/np.hypot(1., gx)
                    axes = axes@np.column_stack((u, np.cross(normal, u), normal))
                if axes[:, 2]@d <= 1e-10:
                    return dict(status="unresolved_orientation")
                v, backward, aliased, _ = paths._tilt(
                    field, delta[None, :], d, frame, axes, pitch, k, point_only=True)
                out[i] = v[0]*np.sqrt(area)
                lost.append(backward)
                alias.append(aliased)
    if nodes is not None:
        out *= np.sqrt(weight)[..., None]
    data["arrival_s"] = np.where(np.isfinite(clocks), clocks, None).tolist()
    missed = "uncovered_nodes" if nodes is not None else "uncovered_pixels"
    data[missed] = int(np.count_nonzero(~np.isfinite(clocks[..., 2])))
    if data["status"] != "arrived":
        return data
    if np.any(np.diff(clocks, axis=-1) <= 0):
        return dict(status="unresolved_clock")
    freq2 = sum(a*a for a in np.meshgrid(*[np.fft.fftfreq(n, pitch) for n in field.shape[:2][::-1]]))
    rejected = paths._power(np.fft.fft2(field, axes=(0, 1), norm="ortho")[freq2 >= k*k])
    pixel = (abs(out)**2).sum(axis=-1)
    data["node_J" if nodes is not None else "pixel_J"] = pixel.tolist()
    data.update(field_sqrt_J=_pairs(out), clock_error_s=max(errors),
                detector_J=float(pixel.sum()), rejected_J=rejected,
                max_backward_J=max(lost, default=0.), max_alias_J=max(alias, default=0.),
                detector_deficit_J=paths._power(field)-rejected-float(pixel.sum()))
    return data


def _response(a, b, begin, end, tau):
    """Integral of a unit-area rectangular arrival through a gated single pole."""
    s = np.where(tau > 0, tau, 1.)
    before = np.maximum(0., np.minimum(b, begin)-a)
    tail = s*np.exp(-np.maximum(0., begin-b)/s)*(-np.expm1(-before/s))*(-np.expm1(-(end-begin)/s))
    during = np.maximum(0., np.minimum(b, end)-np.maximum(a, begin))
    # Avoid subtracting two nearly equal durations for a very slow detector.
    lag = np.maximum(0., end-b)/s
    x = during/s
    small = np.minimum(x, .001)
    remainder = np.where(x < .001, during*small*(.5-small*(1/6-small/24)),
                         during+s*np.expm1(-x))
    direct = during*(-np.expm1(-lag))+np.exp(-lag)*remainder
    return np.where(tau > 0, tail+direct, during)/(b-a)


def _propagate(*, project, source, observation, branch, wavelength_nm, pitch_nm, pulses,
               trajectory, subdivisions, nodes=None):
    """Integrate overlapping rectangular envelopes in the common source carrier frame."""
    from os_optics.config import NumericalConfig
    from os_optics.contracts import ProjectSnapshot
    from os_optics.scene.lower import lower_scene
    from os_optics.optics.materials.library import MaterialLibrary, BUILTIN_MATERIALS
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.optics.materials.index import build_evaluator

    cfg = NumericalConfig()
    model = ProjectSnapshot.model_validate(project)
    scene, _ = lower_scene(model, cfg, MaterialLibrary(model.materials, cfg))
    obs, = [o for o in model.observations if o.observation_id == observation]
    if obs.device_id is not None or obs.detection or obs.acceptance_half_angle_deg is not None:
        raise ValueError("need standalone observation without built-in response")
    pose = obs.pose.to_pose()
    radius = paths._circle(obs.aperture)
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *model.materials)}

    def speed(name):
        g = group_dispersion(materials[name], wavelength_nm, cfg)
        ev = build_evaluator(materials[name], cfg)
        if (g is None or not g.n_group or g.n_group < 0 or ev.absorption_at(wavelength_nm)
                or ev.scattering_per_mm):
            raise ValueError("need transparent path with positive group speed")
        return paths.C/g.n_group

    if not pulses or type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("need pulses and positive subdivisions")
    t = _real(trajectory["times_s"], (len(trajectory["times_s"]),))
    if len(t) < 2 or t[0] != 0 or np.any(np.diff(t) <= 0):
        raise ValueError("need increasing times from zero")
    offsets = _real(trajectory["offset_mm"], (len(t), 3))
    axis = _unit(_real(trajectory["axis"], (3,)))
    angles = _real(trajectory["angles_rad"], t.shape)
    masks = [f for f in scene.surfaces if f.interaction.kind in ("absorber", "aperture_stop")]
    motions = {c: _real(v, offsets.shape) for c, v in trajectory["mask_mm"].items()}
    if (set(motions) != {f.owner_id for f in masks} or source in motions
            or any(k not in ("R", "T") or c in motions for c, _, k in branch)):
        raise ValueError("give one motion per shutter and separate R/T legs")
    shape = np.shape(pulses[0]["field_sqrt_J"])[:2]
    pitch = float(_real(pitch_nm, ()))*1e-6
    grid = paths._grid(*shape, pitch)
    active = np.ones(shape, bool) if radius is None else np.linalg.norm(grid, axis=-1) <= radius
    windows = []
    edges = set()
    for p in pulses:
        start, dt = _real([p["time_s"], p["duration_s"]], (2,))
        if start < 0 or dt <= 0 or start+dt <= start:
            raise ValueError("need positive pulse duration")
        windows.append((start, start+dt, _complex(p["field_sqrt_J"], shape+(2,))/np.sqrt(dt)))
        edges.update([start, start+dt])
    ray = dict(project=model, source=source, observation=None, wavelength_nm=wavelength_nm,
               pitch_nm=pitch_nm, vector=True, field_sqrt_W=pulses[0]["field_sqrt_J"])
    plan, conflict = _plan(ray, masks, motions, t, grid, branch, speed, pose, offsets, cfg,
                           nodes.rim_mm if nodes is not None else 0.)
    if conflict:
        return dict(status="unresolved_mask_order", conflict=conflict)
    route, breaks, final = plan
    if final[2] != obs.medium:
        raise ValueError("observation medium mismatch")
    velocity = speed(obs.medium)
    k = group_dispersion(materials[obs.medium], wavelength_nm, cfg).n*1e6/wavelength_nm
    lo, hi = min(edges), max(edges)
    edges = sorted(edges | {x for x in breaks if lo < x < hi})
    rows = []
    for a, b in zip(edges, edges[1:]):
        live = [u for lo, hi, u in windows if lo <= a and b <= hi]
        if not live:
            continue
        cuts = np.linspace(a, b, subdivisions+1)
        for start, stop in zip(cuts, cuts[1:]):
            dt = stop-start
            if dt <= 0:
                return dict(status="unresolved_clock", slices=rows)
            u = sum(live)*np.sqrt(dt)
            source_J = paths._power(u)
            independent = sum(paths._power(v) for v in live)*dt
            state, visits = _trace(dict(ray, field_sqrt_W=_pairs(u)), route, motions, t, (start+stop)/2)
            row = dict(start_s=start, stop_s=stop, source_J=source_J, visits=visits,
                       interference_J=source_J-independent)
            rows.append(row)
            if state is None:
                row.update(status="not_caught_by_end")
                continue
            events = state[-1]
            row.update(heat_J=sum(e["clipped_W"] for e in events if e["name"][2] == "M"),
                       aperture_J=sum(e["clipped_W"] for e in events if e["name"][2] != "M"),
                       diverted_J=sum(e["diverted_W"] for e in events),
                       prefix_rejected_J=sum(e["rejected_W"] for e in events),
                       remap_deficit_J=sum(e["remap_deficit_W"] for e in events),
                       final_leg_J=paths._power(state[3]))
            row.update(_receive(state, start, stop, pose, grid, active, (t, offsets, axis, angles),
                                velocity, pitch, k, nodes))
            if row["status"] != "arrived":
                continue
            if min(row["detector_deficit_J"], row["remap_deficit_J"]) < -1e-10*source_J:
                row.update(status="unresolved_gain")
    status = next((r["status"] for r in rows if r["status"] != "arrived"), "solved")
    out = dict(status=status, slices=rows, inactive_pixels=int((~active).sum()),
               source_J=sum(r["source_J"] for r in rows),
               interference_J=sum(r["interference_J"] for r in rows),
               uncovered_source_J=sum(r["source_J"] for r in rows
                                      if r["status"] not in ("arrived", "unresolved_gain")))
    if nodes is not None:
        out.pop("inactive_pixels")
    return out


def solve(*, project, source, observation, branch, wavelength_nm, pitch_nm, pulses,
          trajectory, electronics, subdivisions):
    """Integrate overlapping rectangular envelopes in the common source carrier frame."""
    if not pulses:
        raise ValueError("need pulses")
    shape = np.shape(pulses[0]["field_sqrt_J"])[:2]
    gain, tau, dark, begin, end, threshold = [_real(electronics[key], shape) for key in
        ("A_W", "tau_s", "dark_A", "open_s", "close_s", "threshold_C")]
    if np.any((gain < 0) | (tau < 0) | (dark < 0) | (end <= begin) | (threshold < 0)):
        raise ValueError("need nonnegative pixel parameters and positive gate duration")
    out = _propagate(project=project, source=source, observation=observation, branch=branch,
                     wavelength_nm=wavelength_nm, pitch_nm=pitch_nm, pulses=pulses,
                     trajectory=trajectory, subdivisions=subdivisions)
    if out["status"] == "solved":
        photo = np.zeros(shape)
        energy = np.zeros(shape)
        for row in out["slices"]:
            early, _, late = np.moveaxis(row["arrival_s"], -1, 0)
            weight = _response(early, late, begin, end, tau)
            energy += row["pixel_J"]
            photo += gain*np.asarray(row["pixel_J"])*weight
        background = dark*(end-begin)
        total = photo+background
        out["readout"] = dict(pixel_J=energy.tolist(), photo_C=photo.tolist(),
                              dark_C=background.tolist(), total_C=total.tolist(),
                              above_threshold=(total >= threshold).tolist())
    return out


def example():
    """Synthetic two-pulse imaging exposure with a moving disk in a folded arm."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot

    source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    disk = b.beam_dump("X", position=(.018, 0, 0), axis=(1, 0, 0), radius_mm=.00029)
    mirror = b.mirror("B", position=(.060, 0, 0), normal=(-1, 0, 0))
    detector = b.observation_plane("D", position=(.006, 0, 0), normal=(-1, 0, 0), radius_mm=.001)
    scene = ProjectSnapshot(components=(source, disk, mirror), observations=(detector,))
    field = np.zeros((1, 9, 2))
    field[..., 0] = np.sqrt(1e-12/9)
    pulses = [dict(time_s=start, duration_s=1e-6, field_sqrt_J=_pairs(field*phase))
              for start, phase in [(0., 1.), (5e-7, np.exp(1j*np.pi/3))]]
    electronics = dict(A_W=[[.5]*9], dark_A=[[1e-10]*9], tau_s=[[0., 1e-7, 2e-7]*3],
                       open_s=[[0.]*9], close_s=[[1.3e-6]*9], threshold_C=[[9e-14]*9])
    trajectory = dict(times_s=[0., 2e-6], offset_mm=[[0.]*3, [0., 0., .0001]],
                      axis=[0., 0., 1.], angles_rad=[0., .005],
                      mask_mm=dict(X=[[0., -.0008, 0.], [0., .0008, 0.]]))
    return dict(project=scene.model_dump(mode="json", by_alias=True), source="A", observation="D",
                branch=[["B", "face", "R"]], pitch_nm=400, wavelength_nm=600, pulses=pulses,
                electronics=electronics, trajectory=trajectory, subdivisions=1)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
