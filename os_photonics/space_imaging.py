"""Independent imaging pulses through repeated native masks to a moving array."""
import json
import sys

import numpy as np

from . import space_paths as paths
from .space_guide import _pairs, _real


def _arrivals(times, offsets, relative, direction, speed, start):
    """Intersect each moving pixel with the final chief envelope wavefront."""
    axial = relative@direction
    drift = offsets@direction
    result = np.full(axial.shape, np.nan)
    for i, end in enumerate(times[1:]):
        if end <= start:
            continue
        begin = max(start, times[i])
        velocity = (drift[i+1]-drift[i])/(end-times[i])
        slope = speed-velocity
        gap = axial+drift[i]+velocity*(begin-times[i])-speed*(begin-start)
        if begin == start and np.any(gap <= 0):
            return "unresolved_spacing", None
        if slope <= 64*np.finfo(float).eps*(speed+abs(velocity)):
            # The sampled impulse model needs a unique forward crossing.
            if np.isfinite(result).any():
                return "unresolved_crossing", None
            continue
        new = np.isnan(result) & (gap <= slope*(end-begin))
        result[new] = begin+gap[new]/slope
        if np.any(result[new] <= start) or np.any(result[new] > end):
            return "unresolved_clock", None
    return ("arrived" if np.isfinite(result).all() else "not_caught_by_end"), result


def _read(shots, electronics, shape):
    gain, tau, dark, begin, end = [
        _real(electronics[key], shape) for key in
        ("A_W", "tau_s", "dark_A", "open_s", "close_s")]
    if np.any(gain < 0) or np.any(tau < 0) or np.any(dark < 0) or np.any(end <= begin):
        raise ValueError("need nonnegative pixel response and positive gate durations")
    photo = np.zeros(shape)
    for shot in shots:
        arrival = np.array(shot["arrival_s"])
        # Unit-area single-pole impulse response. Use the exact delta limit
        # separately and expm1 for short integration intervals.
        a, b = np.maximum(begin-arrival, 0.), np.maximum(end-arrival, 0.)
        s = np.where(tau > 0, tau, 1.)
        fraction = np.where(tau > 0, -np.exp(-a/s)*np.expm1(-(b-a)/s),
                            (begin <= arrival) & (arrival < end))
        photo += gain*np.array(shot["pixel_J"])*fraction
    background = dark*(end-begin)
    return dict(photo_C=photo.tolist(), dark_C=background.tolist(),
                total_C=(photo+background).tolist())


def _train(project, cfg, branch, grid, relative, offsets, **job):
    """Sort finite native shadows afresh on each specular leg."""
    from os_optics.contracts import ProjectSnapshot
    from os_optics.optics.materials.library import MaterialLibrary
    from os_optics.scene.lower import lower_scene

    model = ProjectSnapshot.model_validate(project)
    scene, _ = lower_scene(model, cfg, MaterialLibrary(model.materials, cfg))
    components = {c.instance_id: c for c in model.components}
    masks = [f for f in scene.surfaces if f.interaction.kind in ("absorber", "aperture_stop")]
    ray = dict(job, project=model, observation=None, vector=True)
    state = paths._trace(branch=[], **ray)
    for step in [*branch, None]:
        point, d, _, _, frame = state[:5]
        # Avoid allocating a pixel x trajectory tensor. These extrema are
        # conservative over every permitted position of the observation.
        if step is None:
            depth = (relative-point)@d
            near = depth.min()+(offsets@d).min()
            far = depth.max()+(offsets@d).max()
        else:
            hit = paths._surface(components[step[0]], step[1], point, d, cfg.ray_min_advance_mm)[1]
            near = far = (hit-point)@d
        spans = []
        for f in masks:
            clipped = paths._mask(f, point, d, frame, grid, cfg, job["mask_slices"])
            if clipped is None:
                continue
            lengths = clipped[1]
            if lengths.min() > far+cfg.ray_min_advance_mm:
                continue
            name = f.owner_id
            spans.append((lengths.min(), lengths.max(), [name, f.surface_id[len(name)+1:], "M"]))
        spans.sort()
        previous, steps = 0., []
        for a, b, mask in spans:
            if a-previous <= cfg.ray_min_advance_mm or near-b <= cfg.ray_min_advance_mm:
                return None, dict(mask=mask, span_mm=[a, b], end_mm=[near, far])
            steps.append(mask)
            previous = b
        if step is not None:
            steps.append(step)
        if steps:
            state = paths._trace(branch=steps, previous=state, **ray)
    return state, None


def solve(*, project, source, observation, wavelength_nm, pitch_nm, branch,
          mask_slices, mounts, pulses, trajectory, electronics):
    """Use a frozen optical train per pulse and a continuously translating terminal."""
    from os_optics.config import NumericalConfig
    from os_optics.contracts import ProjectSnapshot
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.optics.materials.index import build_evaluator
    from os_optics.optics.materials.library import BUILTIN_MATERIALS

    model = ProjectSnapshot.model_validate(project)
    obs, = [o for o in model.observations if o.observation_id == observation]
    if obs.device_id is not None or obs.detection or obs.acceptance_half_angle_deg is not None:
        raise ValueError("need standalone observation without built-in response")
    pose = obs.pose.to_pose()
    axes = pose.rotation
    radius = paths._circle(obs.aperture)
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *model.materials)}
    cfg = NumericalConfig()
    g = group_dispersion(materials[obs.medium], wavelength_nm, cfg)
    ev = build_evaluator(materials[obs.medium], cfg)
    if (g is None or not g.n_group or g.n_group < 0 or ev.absorption_at(wavelength_nm)
            or ev.scattering_per_mm):
        raise ValueError("need transparent final medium with positive group speed")
    t = _real(trajectory["times_s"], (len(trajectory["times_s"]),))
    offsets = _real(trajectory["offset_mm"], (len(t), 3))
    if len(t) < 2 or t[0] != 0 or np.any(np.diff(t) <= 0):
        raise ValueError("give increasing trajectory times starting at zero")
    starts = _real([p["time_s"] for p in pulses], (len(pulses),))
    if not len(starts) or starts[0] < 0 or np.any(np.diff(starts) <= 0):
        raise ValueError("give increasing nonnegative pulse times")
    shape = np.shape(pulses[0]["field_sqrt_J"])[:2]
    grid = paths._grid(*shape, pitch_nm*1e-6)
    active = np.ones(shape, bool) if radius is None else np.linalg.norm(grid, axis=-1) <= radius
    relative = pose.translation+grid@axes[:, :2].T
    masks = {c.instance_id for c in model.components for f in c.surfaces
             if f.interaction.kind in ("absorber", "aperture_stop")}
    if any(k not in ("R", "T") for _, _, k in branch):
        raise ValueError("give specular R/T steps only, masks are discovered")
    if set(mounts) != masks or any(c in masks for c, _, _ in branch) or source in masks:
        raise ValueError("assign one thermal mount per mask component only")
    heat = {c: [] for c in masks}
    thermal = {}
    for c, data in mounts.items():
        capacity, conductance = _real([data["capacity_J_K"], data["conductance_W_K"]], (2,))
        if capacity <= 0 or conductance < 0:
            raise ValueError("invalid mask thermal parameters")
        thermal[c] = capacity, conductance/capacity, _real(data["mm_K"], (3,))

    def rise(c, now):
        capacity, rate, _ = thermal[c]
        return sum(q*np.exp(-rate*(now-at)) for at, q in heat[c] if at <= now)/capacity

    reports = []
    status = "solved"
    for pulse, start in zip(pulses, starts):
        moved = model.model_dump(mode="json", by_alias=True)
        shifts = {}
        for item in moved["components"]:
            c = item["instance_id"]
            if c in mounts:
                shift = thermal[c][2]*rise(c, start)
                shifts[c] = shift.tolist()
                p = item["pose"]
                p["position_mm"] = (p["position_mm"]+shift).tolist()
        field = pulse["field_sqrt_J"]
        if np.shape(field) != (*shape, 2, 2):
            raise ValueError("use common grids with two complex polarizations")
        # The linear path solver also propagates energy-normalized amplitudes.
        state, conflict = _train(moved, cfg, branch, grid, relative, offsets, source=source,
                                 wavelength_nm=wavelength_nm, pitch_nm=pitch_nm,
                                 mask_slices=mask_slices, field_sqrt_W=field)
        if conflict:
            return dict(status="unresolved_mask_order", pulses=reports,
                        time_s=start, conflict=conflict)
        point, d, medium, u, frame, _, path = state
        if medium != obs.medium or d@axes[:, 2] <= 1e-10:
            raise ValueError("need forward matched observation")
        at = start
        events = []
        for row in path:
            at += row["delay_s"]
            c, f, kind = row["name"]
            mask = kind == "M"
            if mask:
                heat[c].append((at, row["clipped_W"]))
            events.append(dict(surface=c+"/"+f, choice=kind, time_s=at,
                               length_mm=row["length_mm"], heat_J=row["clipped_W"] if mask else 0.,
                               aperture_J=0. if mask else row["clipped_W"],
                               diverted_J=row["diverted_W"], rejected_J=row["rejected_W"],
                               remap_deficit_J=row["remap_deficit_W"]))
        budget = {key: sum(e[key] for e in events) for key in
                  ("heat_J", "aperture_J", "diverted_J", "rejected_J", "remap_deficit_J")}
        incident = paths._power(np.asarray(field)@[1, 1j])
        budget.update(source_J=incident, final_leg_J=paths._power(u),
                      prefix_residual_J=incident-sum(budget.values())-paths._power(u))
        outcome, arrival = _arrivals(t, offsets, relative-point, d, paths.C/g.n_group, at)
        report = dict(time_s=start, events=events, budget=budget, status=outcome, shifts_mm=shifts)
        reports.append(report)
        if arrival is not None:
            report["arrival_s"] = [[float(x) if np.isfinite(x) else None for x in row]
                                   for row in arrival]
        if outcome != "arrived":
            status = outcome if status == "solved" else status
            continue
        shift = np.stack([np.interp(arrival, t, v) for v in offsets.T], axis=-1)
        delta = relative-point+shift
        wave, pitch = wavelength_nm*1e-6, pitch_nm*1e-6
        k = g.n/wave
        v, lost, alias, _ = paths._tilt(u, delta, d, frame, axes, pitch, k)
        v[~active] = 0
        pixel = (np.abs(v)**2).sum(axis=-1)
        freq2 = sum(a*a for a in np.meshgrid(*[np.fft.fftfreq(n, pitch) for n in shape[::-1]]))
        rejected = paths._power(np.fft.fft2(u, axes=(0, 1), norm="ortho")[freq2 >= k*k])
        budget.update(detector_J=float(pixel.sum()), backward_J=lost,
                      above_nyquist_J=alias, final_rejected_J=rejected,
                      detector_deficit_J=paths._power(u)-lost-rejected-float(pixel.sum()))
        report.update(field_sqrt_J=_pairs(v), pixel_J=pixel.tolist(),
                      clock_error_s=float(np.max(abs(arrival-at-delta@d*g.n_group/paths.C))))
        if min(budget["detector_deficit_J"], budget["remap_deficit_J"]) < -1e-10*incident:
            status = report["status"] = "unresolved_gain"
    through = max(t[-1], at, *(r["events"][-1]["time_s"] for r in reports if r["events"]))
    summary = {}
    for c in mounts:
        absorbed = sum(q for _, q in heat[c])
        stored = thermal[c][0]*rise(c, through)
        summary[c] = dict(absorbed_J=absorbed, stored_J=stored, bath_J=absorbed-stored,
                          rise_K=rise(c, through))
    out = dict(status=status, pulses=reports, thermal=summary, through_s=through)
    if status == "solved":
        out["readout"] = _read(reports, electronics, shape)
    return out


def example():
    """Synthetic double pass through two opaque curved masks."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot

    laser = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    mirror = b.mirror("B", position=(.060, 0, 0), normal=(-1, 0, 0))
    sensor = b.observation_plane("D", position=(.006, 0, 0), normal=(-1, .05, 0), radius_mm=.0013)
    masks = [b.beam_dump(name, position=(x, y, 0), axis=(1, 0, 0), radius_mm=.00046)
             for name, x, y in (("X", .018, -.0008), ("Y", .041, .0008))]
    scene = ProjectSnapshot(components=(laser, mirror, *masks), observations=(sensor,))
    project = scene.model_dump(mode="json", by_alias=True)
    for component, shape in zip(project["components"][2:], [
            dict(geometry="sphere", center_mm=[0, 0, .002], cap_axis=[0, 0, -1],
                 radius_mm=.002, aperture_radius_mm=.00046),
            dict(geometry="sag", origin_mm=[0, 0, 0], normal=[0, 0, 1], u_axis=[1, 0, 0],
                 aperture=dict(shape="circle", radius_mm=.00046),
                 curvature_per_mm=500., conic=-1.)]):
        component["surfaces"] = [dict(shape, surface_id="dump", interaction=dict(kind="absorber"))]
    field = np.zeros((1, 9, 2))
    field[..., 0] = np.sqrt(1e-12/9)
    mounts = {c: dict(capacity_J_K=1e-12, conductance_W_K=.12, mm_K=[0, .0003, 0])
              for c in ("X", "Y")}
    pixels = dict(A_W=[np.linspace(.4, .6, 9).tolist()], tau_s=[[0., 2e-13, 4e-13]*3],
                  dark_A=[[1e-9]*9], open_s=[[0.]*9], close_s=[[1.4e-12]*9])
    return dict(project=project, source="A", observation="D", wavelength_nm=600, pitch_nm=400,
                branch=[["B", "face", "R"]], mask_slices=4, mounts=mounts,
                pulses=[dict(time_s=x, field_sqrt_J=_pairs(field)) for x in (0., 7e-13)],
                trajectory=dict(times_s=[0., 2e-12], offset_mm=[[0]*3, [-.00002, .00001, 0]]),
                electronics=pixels)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
