"""Discovered and prescribed native surface chains with specular ghosts and tilted pupils."""
import json
import sys

import numpy as np
from scipy.ndimage import map_coordinates

from .space_field import _transport, _oblique
from .space_guide import _real, _complex, _pairs, _unit
from .space_relay import _circle, _power

C = 299792458000.


def ghosts(faces, max_reflections):
    """Enumerate exits of an ordered refracting stack. Keep truncations explicit."""
    if not faces or type(max_reflections) is not int or max_reflections < 0:
        raise ValueError("need ordered faces and nonnegative reflection limit")
    result = dict(front=[], rear=[], truncated=[])
    queue = [(0, 1, 0, [])]
    while queue:
        k, direction, count, branch = queue.pop()
        if not 0 <= k < len(faces):
            result["front" if k < 0 else "rear"].append(branch)
            continue
        component, face = faces[k]
        reflected = branch+[[component, face, "R"]]
        if count < max_reflections:
            queue.append((k-direction, -direction, count+1, reflected))
        else:
            result["truncated"].append(reflected)
        queue.append((k+direction, direction, count, branch+[[component, face, "T"]]))
    return result


def _surface(component, key, point, d, minimum=0.):
    f = next((f for f in component.surfaces if f.surface_id == key), None)
    if not f or f.profile_edge is not None:
        raise ValueError("unknown or profiled face")
    p = component.pose.to_pose()
    if f.geometry == "plane" and not f.holes:
        center = p.translation+p.rotation@f.origin_mm
        normal = p.rotation@f.normal
        if abs(d@normal) < 1e-10:
            raise ValueError("grazing face")
        hit = point+d*((center-point)@normal/(d@normal))
        return f, hit, normal, center, normal, _circle(f.aperture), 0.
    if f.geometry != "sphere":
        raise ValueError("need spherical caps or planes")
    center = p.translation+p.rotation@f.center_mm
    axis = p.rotation@f.cap_axis
    h = center-point
    square = f.radius_mm**2-np.linalg.norm(np.cross(h, d))**2
    if square > 0:
        for length in (h@d-np.sqrt(square), h@d+np.sqrt(square)):
            hit = point+length*d
            normal = _unit(hit-center)
            if length > minimum and normal@axis > 0:
                return f, hit, normal, center, axis, f.aperture_radius_mm, 1/f.radius_mm
    raise ValueError("chief misses spherical cap")


class _Nonpropagating(ValueError):
    pass


def _scatter(f, choice, d, frame, normal, medium, dispersion, wave):
    a = f.interaction
    ci = abs(d@normal)
    if not 1e-10 < ci or choice not in ("R", "T"):
        raise ValueError("need nongrazing R/T path")
    before, after = f.medium_positive, f.medium_negative
    if d@normal > 0:
        before, after = after, before
    if before != medium:
        raise ValueError("incident medium mismatch")
    inward = normal*np.sign(d@normal)
    s = np.cross(d, normal)
    s = frame[:, 1] if np.linalg.norm(s) < 1e-12 else _unit(s)
    p = np.cross(s, d)
    n = dispersion(before).n
    reflected = choice == "R"
    out = d-2*ci*inward if reflected else d
    if a.kind == "refract" and not (a.coating or a.scatter or a.diffractive or a.phases):
        m = dispersion(after).n
        tangent = n/m*(d-ci*inward)
        ct = np.sqrt(1.-tangent@tangent+0j)
        if reflected:
            cs = (n*ci-m*ct)/(n*ci+m*ct)
            cp = (m*ci-n*ct)/(m*ci+n*ct)
        else:
            if ct.imag or ct.real < 1e-10:
                raise _Nonpropagating("no propagating transmitted chief")
            out = tangent+ct.real*inward
            factor = 2*np.sqrt(n*m*ci*ct)
            cs, cp = factor/(n*ci+m*ct), factor/(m*ci+n*ct)
    elif a.kind == "aperture_stop" and not reflected and before == after:
        cs = cp = 1.
    elif a.kind == "mirror" and reflected and not (a.phases or a.scatter):
        if a.reflective_side != ("positive" if d@normal < 0 else "negative"):
            raise ValueError("wrong side of mirror")
        coating = a.coating
        rs = rp = 1.
        if coating:
            if (coating.kind != "constant" or coating.declared_validity is not None
                    or not coating.valid_wavelength_nm[0] <= wave <= coating.valid_wavelength_nm[1]
                    or np.degrees(np.arccos(min(1., ci))) > coating.max_aoi_deg):
                raise ValueError("unsupported mirror domain")
            rs, rp = coating.reflectance_s, coating.reflectance_p
        cs, cp = np.sqrt(rs)*np.exp(1j*a.phase_s_rad), np.sqrt(rp)*np.exp(1j*a.phase_p_rad)
    elif a.kind == "beam_splitter" and before == after == "air":
        local = np.array([[np.linalg.norm(np.cross(d, normal)), 0., d@normal]])
        op = _oblique(a, f.surface_id, wave, local, axial=True)
        cs, cp = (op[0, 1, 1], -op[0, 0, 0]) if reflected else (op[0, 1, 3], op[0, 0, 2])
    else:
        raise ValueError("unsupported interaction or branch")
    out = _unit(out)
    # Carry the incident coordinate labels through reflection without flipping x.
    left = np.column_stack([s, p]).T@frame
    right = np.column_stack([s, np.cross(s, out)])
    dest = right@np.diag([1., -1. if reflected else 1.])@left
    jones = dest.T@right@np.diag([cs, cp])@left
    return out, dest, jones, before if reflected else after


def _sample(field, xy, pitch):
    ny, nx = field.shape[:2]
    ij = xy[..., ::-1]/pitch+np.array([ny-1, nx-1])/2
    return np.stack([map_coordinates(v, ij.transpose(2, 0, 1), order=1, mode="grid-constant")
                     for v in field.transpose(2, 0, 1)], axis=-1)


def _tilt(field, offset, d, frame, axes, pitch, k, *, orders_only=False, point_only=False):
    """Synthesize propagating Fourier orders at actual tilted pixel positions."""
    ny, nx = field.shape[:2]
    freq = np.stack(np.meshgrid(np.fft.fftfreq(nx, pitch),
                                np.fft.fftfreq(ny, pitch)), axis=-1)
    spectrum = np.fft.fft2(field, axes=(0, 1), norm="ortho")
    valid = (freq**2).sum(axis=-1) < k*k
    f = freq[valid]
    ci = np.sqrt(np.maximum(0., 1-(f*f).sum(axis=1)/k**2))
    rays = f@frame.T/k+ci[:, None]*d
    co = rays@axes[:, 2]
    keep = (co > 1e-10) & (ci > 1e-10)
    excluded = _power(spectrum[valid][~keep])
    rays, ci, co = rays[keep], ci[keep], co[keep]
    src = _transport(rays, np.column_stack((frame, d)), ci)
    dst = _transport(rays, axes, co)
    rot = dst.swapaxes(1, 2)@src
    v = (rot@spectrum[valid][keep, :, None])[..., 0]
    # Remove FFT's first-pixel reference before synthesizing about the hit.
    origin = pitch*np.array([nx-1, ny-1])/2
    v *= (np.sqrt(co/ci/(nx*ny))*np.exp(2j*np.pi*(f[keep]@origin)))[:, None]
    if orders_only:
        return v
    flat = np.empty((len(offset) if point_only else ny*nx, 2), complex)
    points = offset.reshape(-1, 3)
    tile = max(1, 262144//max(len(v), 1))
    for i in range(0, len(flat), tile):
        flat[i:i+tile] = np.exp(2j*np.pi*k*(points[i:i+tile]@rays.T))@v
    alias = np.any(abs(k*(rays@axes[:, :2])) > .5/pitch, axis=1)
    return (flat if point_only else flat.reshape(field.shape)), excluded, _power(spectrum[valid][keep][alias]), (rays, ci, v)


def solve(*, project, source, observation, branch, wavelength_nm, pitch_nm, field_sqrt_W,
          vector=False, pixel_delays=False, angular_delays=False, mask_slices=None, max_delay_fields=None):
    if observation is None:
        raise ValueError("need observation")
    return _trace(project=project, source=source, observation=observation, branch=branch,
                  wavelength_nm=wavelength_nm, pitch_nm=pitch_nm, field_sqrt_W=field_sqrt_W,
                  vector=vector, pixel_delays=pixel_delays, angular_delays=angular_delays,
                  mask_slices=mask_slices, max_delay_fields=max_delay_fields)


def _grid(ny, nx, pitch):
    return np.stack(np.meshgrid(*[(np.arange(k)-(k-1)/2)*pitch for k in (nx, ny)]), axis=-1)


def _mask(face, point, d, frame, xy, cfg, mask_slices):
    """Project each envelope node onto a native thin mask, including bypass."""
    from os_optics.optics.surfaces.geometry import support_of, aperture_inside, intersect

    kind = face.interaction.kind
    if face.geometry in ("sphere", "sag") and kind == "absorber":
        if face.interaction.scatter:
            raise ValueError("need nonscattering mask")
        origins = point+xy.reshape(-1, 2)@frame.T
        hit = intersect(face, origins, np.broadcast_to(d, origins.shape), cfg)
        dark = np.isfinite(hit.t)
        if not dark.any():
            return None
        lengths = hit.t[dark]
        return dark.reshape(xy.shape[:2]), lengths
    if (face.geometry != "plane" or kind not in ("absorber", "aperture_stop")
            or face.interaction.scatter or face.profile_edge or face.walls):
        raise ValueError("need a planar nonscattering stop or absorber")
    cosine = d@face.normal
    if abs(cosine) <= cfg.parallel_dot_tol:
        return None
    length = (face.origin-point)@face.normal/cosine
    if not mask_slices and length <= cfg.ray_min_advance_mm:
        return None
    center = point+length*d
    offset = xy.reshape(-1, 2)@frame.T
    tangent = offset-((offset@face.normal)/cosine)[:, None]*d
    rel = center-face.origin+tangent
    uv = rel@face.u_axis, rel@face.v_axis, cfg.aperture_edge_tol_mm
    dark = aperture_inside(support_of(face), *uv)
    if kind == "aperture_stop":
        dark &= ~aperture_inside(face.aperture, *uv)
    if not dark.any():
        return None
    lengths = np.full(int(dark.sum()), length)
    if mask_slices:
        lengths -= (offset[dark]@face.normal)/cosine
        if lengths.max() <= cfg.ray_min_advance_mm:
            return None
        if lengths.min() <= cfg.ray_min_advance_mm:
            raise ValueError("mask spans start of propagation")
    return dark.reshape(xy.shape[:2]), lengths


def _planes(dark, lengths, mask_slices):
    """Group parallel hits in axial bins. Advance to the last hit in each."""
    if not mask_slices or mask_slices == 1 or np.ptp(lengths) == 0:
        yield dark, float(lengths.min()), float(lengths.max())
        return
    bins = np.minimum(mask_slices-1, np.floor(
        mask_slices*((lengths-lengths.min())/np.ptp(lengths))))
    pixels = np.flatnonzero(dark)
    indices = np.argsort(bins)
    for group in np.split(indices, np.flatnonzero(np.diff(bins[indices]))+1):
        part = np.zeros_like(dark)
        part.flat[pixels[group]] = True
        yield part, float(lengths[group].min()), float(lengths[group].max())


def _trace(*, project, source, observation, branch, wavelength_nm, pitch_nm, field_sqrt_W,
           vector=False, pixel_delays=False, angular_delays=False, mask_slices=None,
           max_delay_fields=None, previous=None, capture_mask=None):
    """Transport one paraxial envelope, with carrier referred to detector origin."""
    from os_optics.contracts import ProjectSnapshot
    from os_optics.config import NumericalConfig
    from os_optics.optics.materials.library import BUILTIN_MATERIALS
    from os_optics.optics.materials.index import build_evaluator
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.contracts.materials import GRADIENT_MEDIA, UniaxialMaterial

    if mask_slices is not None and (
            not vector or type(mask_slices) is not int or mask_slices < 1):
        raise ValueError("mask_slices requires vector synthesis and a positive integer")
    if max_delay_fields is not None and (
            not angular_delays or type(max_delay_fields) is not int or max_delay_fields < 1):
        raise ValueError("max_delay_fields requires angular_delays and a positive integer")
    if angular_delays and not vector:
        raise ValueError("angular delays require vector synthesis")
    scene = ProjectSnapshot.model_validate(project)
    entries = {c.instance_id: c for c in scene.components}
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *scene.materials)}
    wave, pitch = float(_real(wavelength_nm, ())), float(_real(pitch_nm, ()))*1e-6
    beam = entries[source]
    if not beam.source or beam.source.wavelength_nm != wave or min(wave, pitch) <= 0:
        raise ValueError("need matched native source and positive pitch")
    medium = beam.source.medium
    pose = beam.pose.to_pose()
    point, d, frame = pose.translation, pose.rotation[:, 2], pose.rotation[:, :2]
    ny, nx = np.shape(field_sqrt_W)[:2]
    if not min(ny, nx):
        raise ValueError("empty grid")
    field = _complex(field_sqrt_W, (ny, nx, 2))
    incident = _power(field)
    xy = _grid(ny, nx, pitch)
    freq2 = sum(q**2 for q in np.meshgrid(*[np.fft.fftfreq(k, pitch) for k in (nx, ny)]))
    path = []
    cfg = NumericalConfig()
    packets = {0.: field} if max_delay_fields else {}
    if previous is not None:
        point, d, medium, field, frame, packets, prior = previous
        path = prior.copy()

    def dispersion(name):
        model = materials[name]
        if isinstance(model, GRADIENT_MEDIA) or isinstance(model, UniaxialMaterial):
            raise ValueError("need uniform isotropic media")
        g = group_dispersion(model, wave, cfg)
        ev = build_evaluator(model, cfg)
        if (g is None or not g.n_group or g.n_group < 0 or g.k2 is None
                or ev.absorption_at(wave) != 0 or ev.scattering_per_mm):
            raise ValueError("need transparent material with group dispersion")
        return g

    def march(hit, name, *, last=False):
        nonlocal field, point, packets
        length = (hit-point)@d
        if length <= 0:
            raise ValueError("path is not forward along current chief")
        point = hit
        g = dispersion(medium)
        k = g.n*1e6/wave
        spectrum = np.fft.fft2(field, axes=(0, 1), norm="ortho")
        rejected = _power(spectrum[freq2 >= k*k])
        phase = 2j*np.pi*length*np.sqrt(np.maximum(k*k-freq2, 0.))
        transfer = np.where(freq2 < k*k, np.exp(phase), 0.)[..., None]
        spectrum *= transfer
        field = np.fft.ifft2(spectrum, axes=(0, 1), norm="ortho")
        row = dict(name=name, hit_mm=hit.tolist(), direction=d.tolist(), frame=frame.tolist(),
                   medium=medium, length_mm=length, optical_length_mm=length*g.n,
                   delay_s=length*g.n_group/C, material_gdd_s2=length*g.k2/C**2,
                   rejected_W=rejected)
        if packets:
            # Resolve each propagation separately. A mask, remap or lens
            # can mix angular orders, so keep all intermediate delays.
            advanced = {}
            shells = np.unique(freq2[freq2 < k*k]) if not last else [None]
            for time, u in packets.items():
                freq = np.fft.fft2(u, axes=(0, 1), norm="ortho")*transfer
                for square in shells:
                    t = time if last else time+row["delay_s"]*k/np.sqrt(k*k-square)
                    if t not in advanced and len(advanced) >= max_delay_fields:
                        raise ValueError("max_delay_fields exceeded")
                    selected = freq if last else np.where((freq2 == square)[..., None], freq, 0.)
                    v = np.fft.ifft2(selected, axes=(0, 1), norm="ortho")
                    advanced[t] = advanced.get(t, 0.)+v
            packets = advanced
            row["delay_fields"] = len(packets)
        path.append(row)
        return row

    native = None
    for key, face, choice in branch:
        if choice == "M":
            if native is None:
                from os_optics.optics.materials.library import MaterialLibrary
                from os_optics.scene.lower import lower_scene
                native, _ = lower_scene(scene, cfg, MaterialLibrary(scene.materials, cfg))
            mask = native.surfaces[native.surface_index[key+"/"+face]]
            shade = _mask(mask, point, d, frame, xy, cfg, mask_slices)
            if shade is None or mask.medium_pos != medium or mask.medium_neg != medium:
                raise ValueError("mask misses grid or changes medium")
            shadow, lengths = shade
            origin = point
            for j, (dark, near, far) in enumerate(_planes(shadow, lengths, mask_slices)):
                row = march(origin+far*d, [key, face, choice])
                clipped = _power(field[dark])
                if capture_mask is not None:
                    capture_mask.append(np.where(dark[..., None], field, 0.).ravel())
                field[dark] = 0
                for u in packets.values():
                    u[dark] = 0
                row.update(clipped_W=clipped, output_W=_power(field),
                           mask_depth_mm=[near, far], masked_pixels=int(dark.sum()),
                           remap_deficit_W=0., diverted_W=0.)
                if mask_slices:
                    row.update(mask_plane=j)
            continue
        f, hit, normal, center, axis, radius, curvature = _surface(
            entries[key], face, point, d, cfg.ray_min_advance_mm if previous else 0.)
        row = march(hit, [key, face, choice])
        out, dest, jones, after = _scatter(f, choice, d, frame, normal, medium, dispersion, wave)
        offset = xy@frame.T
        tangent = offset-((offset@normal)/(d@normal))[..., None]*d
        rho = hit-center+tangent
        clear = True if radius is None else np.linalg.norm(np.cross(rho, axis), axis=-1) <= radius
        before = _power(field)
        field = np.where(np.asarray(clear)[..., None], field, 0.)
        row["clipped_W"] = before-_power(field)
        before = _power(field)
        field = field@jones.T
        row["diverted_W"] = before-_power(field)
        before = _power(field)
        # Tangent-plane projection and quadratic sag on the output grid.
        offset = xy@dest.T
        tangent = offset-((offset@normal)/(out@normal))[..., None]*out
        sag = -.5*curvature*(tangent*tangent).sum(axis=-1)
        change = (dispersion(medium).n*d-dispersion(after).n*out)@normal
        scale = np.sqrt(abs((d@normal)/(out@normal)))
        sample_xy = tangent@frame
        factor = (scale*np.exp(2j*np.pi*1e6*change*sag/wave))[..., None]
        field = _sample(field, sample_xy, pitch)*factor
        for time, u in packets.items():
            clipped = np.where(np.asarray(clear)[..., None], u, 0.)
            packets[time] = _sample(clipped@jones.T, sample_xy, pitch)*factor
        row.update(remap_deficit_W=before-_power(field), output_W=_power(field),
                   jones=_pairs(jones))
        d, frame, medium = out, dest, after

    if observation is None:
        return point, d, medium, field, frame, packets, path
    obs = {o.observation_id: o for o in scene.observations}[observation]
    pose = obs.pose.to_pose()
    center, axes = pose.translation, pose.rotation
    if obs.device_id is not None:
        parent = entries[obs.device_id].pose.to_pose()
        center = parent.translation+parent.rotation@center
        axes = parent.rotation@axes
    cosine = d@axes[:, 2]
    if (obs.medium != medium or cosine < 1e-10 or obs.detection
            or obs.acceptance_half_angle_deg is not None):
        raise ValueError("need forward matched observation without response")
    hit = point+d*((center-point)@axes[:, 2]/cosine)
    row = march(hit, observation, last=True)
    offset = xy@axes[:, :2].T+(center-hit)
    before = _power(field)
    g = dispersion(medium)
    if vector:
        field, lost, alias, orders = _tilt(field, offset, d, frame, axes, pitch, g.n*1e6/wave)
        row.update(backward_or_grazing_W=lost, above_nyquist_W=alias)
    else:
        field = _sample(field, offset@frame, pitch)@(frame.T@_transport(d, axes, cosine))
        field *= (np.sqrt(cosine)*np.exp(2j*np.pi*g.n*1e6/wave*(offset@d)))[..., None]
    row["remap_deficit_W"] = before-_power(field)
    radius = _circle(obs.aperture)
    before = _power(field)
    if radius is not None:
        field[np.linalg.norm(xy, axis=-1) > radius] = 0
    row.update(clipped_W=before-_power(field), output_W=_power(field))
    extra = (center-hit)@d
    result = dict(path=path, input_W=incident, retained_W=_power(field),
                field_sqrt_W=_pairs(field), detector_axes=axes.tolist(),
                delay_s=sum(r["delay_s"] for r in path)+extra*g.n_group/C,
                material_gdd_s2=sum(r["material_gdd_s2"] for r in path)+extra*g.k2/C**2,
                optical_length_mm=sum(r["optical_length_mm"] for r in path)+extra*g.n)
    if angular_delays:
        rays, ci, v = orders
        # At fixed transverse spatial frequency, d(k_z)/d(omega) =
        # n_group/(c cos(theta)). Store the separable time law, not a
        # pixels x directions tensor. The reference plane passes through hit.
        active = np.ones((ny, nx), bool) if radius is None else np.linalg.norm(xy, axis=-1) <= radius
        axial = row["length_mm"]+offset@d
        if np.any(axial[active] <= 0):
            raise ValueError("active detector crosses start of last leg")
        result["angular"] = dict(
            prior_s=sum(r["delay_s"] for r in path[:-1]),
            axial_s=(axial*g.n_group/C).tolist(), inverse_cosine=(1/ci).tolist(),
            directions=rays.tolist(), cycles_per_mm=g.n*1e6/wave,
            offset_mm=offset.tolist(), active=active.tolist(), amplitude_sqrt_W=_pairs(v))
        if packets:
            result["angular"]["histories"] = [
                dict(prior_s=time, amplitude_sqrt_W=_pairs(
                    _tilt(u, offset, d, frame, axes, pitch, g.n*1e6/wave, orders_only=True)))
                for time, u in sorted(packets.items())]
    if pixel_delays:
        result["pixel_delay_s"] = (result["delay_s"]+(xy@axes[:, :2].T@d)*g.n_group/C).tolist()
    return result


def discover(*, project, source, observation, wavelength_nm, pitch_nm, field_sqrt_W,
             max_hits, max_reflections, vector=False, pixel_delays=False, pixel_masks=False,
             angular_delays=False, mask_slices=None, max_delay_fields=None):
    """Find specular routes to one terminal plane by nearest native chief hit."""
    from os_optics.contracts import ProjectSnapshot
    from os_optics.config import NumericalConfig
    from os_optics.optics.materials.library import MaterialLibrary
    from os_optics.optics.surfaces.geometry import intersect, aperture_inside
    from os_optics.scene.lower import lower_scene

    if any(type(x) is not int or x < 0 for x in (max_hits, max_reflections)):
        raise ValueError("need nonnegative integer limits")
    if mask_slices is not None and not pixel_masks:
        raise ValueError("mask_slices requires pixel_masks")
    model = ProjectSnapshot.model_validate(project)
    if observation not in {o.observation_id for o in model.observations}:
        raise ValueError("unknown terminal plane")
    cfg = NumericalConfig()
    scene, _ = lower_scene(model, cfg, MaterialLibrary(model.materials, cfg))
    job = dict(project=model, source=source, wavelength_nm=wavelength_nm, pitch_nm=pitch_nm,
               field_sqrt_W=field_sqrt_W, vector=vector, pixel_delays=pixel_delays,
               angular_delays=angular_delays, mask_slices=mask_slices, max_delay_fields=max_delay_fields)
    initial = _trace(**job, observation=None, branch=[])
    incident = _power(initial[3])
    if pixel_masks:
        xy = _grid(*initial[3].shape[:2], float(pitch_nm)*1e-6)
    total = np.zeros_like(initial[3])
    branches, terminals, arrivals = [], [], []
    losses = dict(rejected_W=0., clipped_W=0., interaction_deficit_W=0., remap_deficit_W=0.)

    def account(power, rows):
        # All children share one incoming propagation and aperture. Each
        # outgoing branch undergoes its own projection after scattering.
        incoming = rows[0]
        for key in ("rejected_W", "clipped_W"):
            losses[key] += incoming[key]
            power -= incoming[key]
        for row in rows:
            losses["remap_deficit_W"] += row["remap_deficit_W"]
            power -= row["output_W"]+row["remap_deficit_W"]
        losses["interaction_deficit_W"] += power

    pending = [([], 0, initial)]
    while pending:
        branch, reflections, current = pending.pop()
        point, d, medium, field, frame, _, path = current
        prefix = dict(branch=branch, prefix_W=_power(field), medium=medium,
                      point_mm=point.tolist(), direction=d.tolist())
        if pixel_masks:
            prefix["masks"] = [r for r in path if "masked_pixels" in r]
            if path and path[-1].get("masked_pixels") == xy.shape[0]*xy.shape[1]:
                terminals.append(dict(prefix, reason="opaque_mask"))
                continue
        if reflections > max_reflections:
            terminals.append(dict(prefix, reason="reflection_limit"))
            continue
        candidates = []
        for face in scene.surfaces:
            a = face.interaction
            target = a.kind == "observe" and a.observation_id == observation
            if a.kind == "observe" and not target and not a.absorbing:
                continue
            if pixel_masks and a.kind in ("absorber", "aperture_stop"):
                shade = _mask(face, point, d, frame, xy, cfg, mask_slices)
                if shade is not None:
                    _, lengths = shade
                    length = float(lengths.max())
                    candidates.append((length, face, point+length*d, False, "M", float(lengths.min())))
                continue
            hit = intersect(face, point[None], d[None], cfg)
            if not np.isfinite(hit.t[0]):
                continue
            if a.kind == "observe":
                if target and face.normal@d <= 0:
                    continue
                if a.active_aperture and not aperture_inside(
                        a.active_aperture, hit.u, hit.v, cfg.aperture_edge_tol_mm)[0]:
                    continue
            classification = "clear" if hit.inside[0] else "blocked"
            candidates.append((hit.t[0], face, hit.point[0], target, classification, hit.t[0]))
        if not candidates:
            terminals.append(dict(prefix, reason="escaped"))
            continue
        candidates.sort(key=lambda x: x[0])
        dist, face, center, target, classification, _ = candidates[0]
        if any(c[5]-dist <= cfg.ray_min_advance_mm for c in candidates[1:]):
            raise ValueError("ambiguous coincident surfaces")
        prefix.update(next_surface=face.surface_id, hit_mm=center.tolist())
        if target:
            row = _trace(**job, observation=observation, branch=[], previous=current)
            total += _complex(row.pop("field_sqrt_W"), field.shape)
            account(prefix["prefix_W"], [row["path"][-1]])
            arrivals.append(row)
            branches.append(branch)
            continue
        kind = face.interaction.kind
        if classification != "M" and (classification == "blocked" or kind in ("absorber", "observe")):
            terminals.append(dict(prefix, reason="blocked" if classification == "blocked" else "absorber"))
            continue
        if len(branch) >= max_hits:
            terminals.append(dict(prefix, reason="hit_limit"))
            continue
        choices = {"mirror": "R", "refract": "RT", "beam_splitter": "RT",
                   "aperture_stop": "T"}.get(kind)
        if classification == "M":
            choices = "M"
        if not choices:
            raise ValueError("unsupported interaction "+face.surface_id)
        children = []
        for choice in choices:
            name = face.surface_id[len(face.owner_id)+1:]
            extended = branch+[[face.owner_id, name, choice]]
            try:
                state = _trace(**job, branch=extended[-1:], observation=None, previous=current)
            except _Nonpropagating:
                terminals.append(dict(prefix, branch=extended, reason="nonpropagating",
                                      prefix_W=0.))
                continue
            # Each internal depth plane has its own diffraction and losses.
            # Only the last one enters the ordinary child accounting.
            for row in state[-1][len(path):-1]:
                account(prefix["prefix_W"], [row])
                prefix["prefix_W"] = row["output_W"]
            children.append(state[-1][-1])
            pending.append((extended, reflections+int(choice == "R"), state))
        account(prefix["prefix_W"], children)
    reasons = {}
    for terminal in terminals:
        key = terminal["reason"]
        reasons[key] = reasons.get(key, 0.)+terminal["prefix_W"]
    arrival = sum(r["retained_W"] for r in arrivals)
    budget = dict(losses, terminal_W=reasons, arrival_W=arrival,
                  limited_W=sum(reasons.get(k, 0.) for k in ("reflection_limit", "hit_limit")),
                  residual_W=incident-sum(losses.values())-sum(reasons.values())-arrival)
    limits = dict(max_hits=max_hits, max_reflections=max_reflections, pixel_masks=pixel_masks)
    if mask_slices:
        limits["mask_slices"] = mask_slices
    return dict(input_W=incident, branches=branches, arrivals=arrivals, terminals=terminals,
                field_sqrt_W=_pairs(total), coherent_W=_power(total),
                sum_arrival_W=arrival, branch_budget=budget,
                limits=limits)


if __name__ == "__main__":
    action = ghosts if sys.argv[1:] == ["--ghosts"] else solve
    if sys.argv[1:] == ["--discover"]:
        action = discover
    print(json.dumps(action(**json.load(sys.stdin)), allow_nan=False))
