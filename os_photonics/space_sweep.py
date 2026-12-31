"""Discover retarded specular routes and moving shadows on a sampled hot bench."""
from copy import deepcopy
import json
import sys

import numpy as np

from . import space_motion, space_network, space_paths as paths, space_transit
from .space_field import _window
from .space_guide import _complex, _pairs, _real
from .space_transit import _Motion, _Unresolved, _hit


def _channel(*, start, audit, project, source, observation, wavelength_nm, pitch_nm,
             launch, collect, routing, discovery, vector=False, trajectory=None,
             pixel_delays=False, mask_zones=None, exposure=False):
    from os_optics.config import NumericalConfig
    from os_optics.contracts import ProjectSnapshot
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.optics.materials.library import BUILTIN_MATERIALS, MaterialLibrary
    from os_optics.optics.surfaces.geometry import intersect
    from os_optics.scene.lower import lower_scene

    if set(discovery) != {"max_hits", "max_reflections"} or any(
            type(v) is not int or v < 0 for v in discovery.values()):
        raise ValueError("need nonnegative hit and reflection limits")
    _window([0, 0, 0], np.eye(3), pitch_nm, launch)
    output = _window([0, 0, 0], np.eye(3), pitch_nm, collect)["basis"]
    if np.shape(launch)[1:] != np.shape(collect)[1:]:
        raise ValueError("need common detector and source grids")
    n, m = len(launch), len(collect)
    route = _complex(routing, (n+m, m))
    cfg = NumericalConfig()
    model = ProjectSnapshot.model_validate(project)
    scene, _ = lower_scene(model, cfg, MaterialLibrary(model.materials, cfg))
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *model.materials)}
    names = {c.instance_id for c in model.components}
    if (len(model.observations) != 1 or model.observations[0].observation_id != observation
            or model.observations[0].device_id is not None or observation in names):
        raise ValueError("need one standalone terminal with distinct ID")
    if any(f.geometry != "plane" for f in scene.surfaces):
        raise ValueError("sweep requires planar surfaces")
    names.add(observation)
    project = model.model_dump(mode="json", by_alias=True)
    trajectory = trajectory or dict(times_s=[0., 1.], bodies=[])
    times = _real(trajectory["times_s"], (len(trajectory["times_s"]),))
    if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing trajectory knots from zero")
    motions = {}
    for body in trajectory["bodies"]:
        motion = _Motion(body, times)
        for name in body["members"]:
            if name not in names or name in motions:
                raise ValueError("unknown or repeated trajectory member")
            motions[name] = motion

    if not exposure and (pixel_delays or mask_zones is not None):
        raise ValueError("use space_exposure for mask heat or pixel times")
    if pixel_delays and observation in motions:
        raise ValueError("pixel times need a frame-held observer")
    mask_zones = {} if mask_zones is None else mask_zones
    masks = {face.surface_id for face in scene.surfaces
             if face.interaction.kind in ("absorber", "aperture_stop")}
    if not set(mask_zones) <= masks:
        raise ValueError("need native mask surface IDs")
    heat = {}

    def placed(name, k, t):
        if name not in motions:
            return project
        moved = deepcopy(project)
        motions[name].place(moved, name, min(k, len(times)-2), min(t, times[-1]))
        return moved

    def index(t):
        return int(np.searchsorted(times, t, side="right"))-1

    def nearest(current, t, previous):
        point, d, medium, field, frame, _, _ = current
        g = group_dispersion(materials[medium], wavelength_nm, cfg)
        if g is None or not g.n_group or g.n_group < 0:
            raise ValueError("need positive group speed")
        speed = paths.C/g.n_group
        xy = paths._grid(*field.shape[:2], pitch_nm*1e-6)
        for k in range(index(t), len(times)):
            candidates = []
            begin = max(t, times[k])
            for face in scene.surfaces:
                kind = face.interaction.kind
                name = observation if kind == "observe" else face.owner_id
                motion = motions.get(name)
                departing = previous == face.surface_id and begin == t
                if motion and k < len(times)-1:
                    hit = _hit(motion, k, begin, t, point, d*speed,
                               face.origin, face.normal, departing)
                    if hit is None:
                        continue
                    at, margin = hit
                else:
                    if departing:
                        continue
                    # The trajectory holds its last pose after the final knot.
                    center, normal = face.origin, face.normal
                    if motion:
                        p, r = motion.segment(k-1)[0](times[-1])
                        center, normal = p+r.apply(center-motion.pivot), r.apply(normal)
                    cosine = d@normal
                    if abs(cosine) <= cfg.parallel_dot_tol:
                        continue
                    length = (center-point)@normal/cosine
                    at, margin = t+length/speed, speed*abs(cosine)
                    if at < begin or (k+1 < len(times) and at > times[k+1]):
                        continue
                if (at-t)*speed <= cfg.ray_min_advance_mm:
                    raise _Unresolved("unresolved_spacing", dict(surface=face.surface_id))
                # Query native finite support in the original rigid frame.
                a, direction, axes = point, d, frame
                if motion:
                    p, r = motion.segment(min(k, len(times)-2))[0](min(at, times[-1]))
                    a = motion.pivot+r.inv().apply(point-p)
                    direction, axes = r.inv().apply(d), r.inv().as_matrix()@frame
                if kind == "observe":
                    if direction@face.normal <= 0:
                        continue
                    choices = ""
                elif kind in ("absorber", "aperture_stop"):
                    if paths._mask(face, a, direction, axes, xy, cfg, None) is None:
                        continue
                    choices = "M"
                else:
                    cross = intersect(face, a[None], direction[None], cfg)
                    if not np.isfinite(cross.t[0]):
                        continue
                    choices = {"refract": "RT", "beam_splitter": "RT", "mirror": "R"}[kind]
                    if not cross.inside[0]:
                        choices = None
                candidates.append((at, name, face, margin, choices))
            if candidates:
                candidates.sort(key=lambda row: row[0])
                if len(candidates) > 1 and (candidates[1][0]-candidates[0][0])*speed <= cfg.ray_min_advance_mm:
                    raise _Unresolved("unresolved_spacing", dict(frame=k))
                return k, candidates[0]
        return None

    base = dict(source=source, wavelength_nm=wavelength_nm, pitch_nm=pitch_nm, vector=vector)
    states = [paths._trace(project=placed(source, index(start), start), observation=None,
                           branch=[], field_sqrt_W=mode, **base) for mode in launch]
    pending = [(start, states, None, [], 0)]
    branches, taps, terminals, arrivals = [], [], [], []
    while pending:
        t, states, previous, branch, reflections = pending.pop()
        prefix = dict(branch=branch, time_s=t, prefix_W=[paths._power(s[3]) for s in states],
                      columns=[s[-1] for s in states])
        if reflections > discovery["max_reflections"]:
            terminals.append(dict(prefix, reason="reflection_limit"))
            continue
        hit = nearest(states[0], t, previous)
        if hit is None:
            terminals.append(dict(prefix, reason="escaped"))
            continue
        k, (at, name, face, margin, choices) = hit
        if choices is None or (choices and len(branch) >= discovery["max_hits"]):
            terminals.append(dict(prefix, reason="blocked" if choices is None else "hit_limit",
                                  next_surface=face.surface_id, time_s=at))
            continue
        moved = placed(name, k, at)
        for choice in choices or [None]:
            step = [[name, face.surface_id[len(name)+1:], choice]] if choice else []
            capture = [] if choice == "M" and face.surface_id in mask_zones else None
            try:
                children = [paths._trace(project=moved, observation=None if choice else observation,
                                         branch=step, previous=s, field_sqrt_W=mode,
                                         capture_mask=capture, pixel_delays=pixel_delays, **base)
                            for mode, s in zip(launch, states)]
            except paths._Nonpropagating:
                continue
            for child in children:
                row = (child[-1] if choice else child["path"])[-1]
                err = t+row["delay_s"]-at
                row.update(time_s=at, clock_error_s=err, slope_margin_mm_s=margin, frame_index=k)
                if abs(err) > 128*np.finfo(float).eps*at:
                    raise _Unresolved("unresolved_clock", dict(frame=k, clock_error_s=err))
            if capture is not None:
                if face.surface_id in heat:
                    raise _Unresolved("unresolved_mask_return", dict(surface=face.surface_id))
                heat[face.surface_id] = dict(delay_s=at-start, matrix=_pairs(np.stack(capture, axis=1)))
            if choice:
                if choice == "M" and children[0][-1][-1]["masked_pixels"] == np.prod(states[0][3].shape[:2]):
                    terminals.append(dict(reason="opaque_mask", time_s=at, branch=branch+step,
                                          columns=[c[-1] for c in children], prefix_W=[0.]*n))
                else:
                    pending.append((at, children, face.surface_id, branch+step, reflections+(choice == "R")))
            else:
                columns = [_complex(c.pop("field_sqrt_W"), states[0][3].shape).ravel() for c in children]
                fields = np.stack(columns, axis=1)
                matrix = output.conj().T@fields
                if pixel_delays:
                    times_grid = np.repeat(np.asarray(children[0]["pixel_delay_s"]).ravel(), 2)
                    # Each active sample has to stay beyond the start of the last leg.
                    prior = sum(row["delay_s"] for row in children[0]["path"][:-1])
                    for delay in np.unique(times_grid):
                        indices = times_grid == delay
                        part = output[indices].conj().T@fields[indices]
                        if delay <= prior:
                            raise _Unresolved("unresolved_spacing", dict(surface=face.surface_id))
                        if delay > prior:
                            taps.append(dict(delay_s=float(delay), matrix=_pairs(route@part)))
                else:
                    taps.append(dict(delay_s=at-start, matrix=_pairs(route@matrix)))
                branches.append(branch)
                arrivals.append(dict(time_s=at, columns=children, matrix=_pairs(matrix)))
    if not taps:
        # Dark paths still debit launched energy. Book it at the last known
        # termination, or leave a direct escape without transit time unresolved.
        delay = max(r["time_s"]-start for r in terminals)
        if delay <= 0:
            raise _Unresolved("unresolved_escape", dict(terminals=terminals))
        taps.append(dict(delay_s=delay, matrix=_pairs(np.zeros((n+m, n)))))
    audit.append(dict(arrivals=arrivals, terminals=terminals))
    return dict(branches=branches, taps=taps, heat=heat)


def solve(**job):
    """Run the sampled thermal network using swept rather than frozen discovery."""
    return space_motion.solve(**job, swept=True)


def example():
    """Synthetic translating shutter ahead of a plate and a hot receiver."""
    from os_optics import builders as b

    job = space_network.example()
    sample = space_transit.example()
    forward, backward = job["carriers"][0]["paths"]
    backward["channel"]["project"]["observations"][0]["pose"]["position_mm"][0] = .085
    project = sample["project"]
    dump = b.beam_dump("X", position=(.013, 0, 0), axis=(1, 0, 0), radius_mm=.00015)
    project["components"].append(dump.model_dump(mode="json", by_alias=True))
    times = [x/paths.C for x in (0, .013, .073, .132, .6)]
    shutter = dict(members=["X"], pivot_mm=[.013, 0, 0], rotation_rad=[[0]*3]*len(times),
                   offset_mm=[[0, y, 0] for y in (.001, 0, .001, .001, .001)])
    sensor = dict(members=["D"], pivot_mm=[.06, 0, 0], rotation_rad=[[0]*3]*len(times),
                  offset_mm=[[t*3e6, 0, 0] for t in times])
    forward["channel"] = dict(forward["channel"], project=project,
                              discovery=dict(max_hits=4, max_reflections=2),
                              trajectory=dict(times_s=times, bodies=[shutter, sensor]))
    forward["motion"] = {"D": 0}
    job["motion_mm_K"] = [[[0, 2e-5], [0, 0], [0, 0]]]
    for frame in job["frames"]:
        frame["offset_mm"] = [[0, 0, 0]]
    job["max_products"] = 10000
    return job


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
