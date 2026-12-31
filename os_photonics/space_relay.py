"""Unfolded native imaging trains and delayed narrowband return channels."""
import json
import sys

import numpy as np

from .space_guide import _complex, _pairs, _real
from .space_field import _window, _transport


def _circle(a):
    if a is None:
        return None
    if a.shape != "circle" or a.center_offset_mm != (0, 0) or a.obstruction_radius_mm:
        raise ValueError("need a centered unobstructed circle")
    return a.radius_mm


def _vertex(face):
    if face.profile_edge is not None:
        raise ValueError("profile edges unsupported")
    if face.geometry == "plane":
        if (face.origin_mm[:2] != (0, 0) or face.normal[:2] != (0, 0) or face.holes):
            raise ValueError("need an axial plane")
        return face.origin_mm[2], face.normal[2], _circle(face.aperture), 0.
    if face.geometry == "sphere" and face.center_mm[:2] == face.cap_axis[:2] == (0, 0):
        sign = face.cap_axis[2]
        return (face.center_mm[2]+sign*face.radius_mm, sign,
                face.aperture_radius_mm, -sign/face.radius_mm)
    raise ValueError("need a centered spherical cap or plane")


def register(*, project, source, train, observation, wavelength_nm):
    """Return power-wave frames and vertex gaps for one prescribed chief path."""
    from os_optics.contracts import ProjectSnapshot
    from os_optics.config import NumericalConfig
    from os_optics.optics.materials.library import BUILTIN_MATERIALS
    from os_optics.optics.materials.index import build_evaluator
    from os_optics.optics.materials.group import group_dispersion
    from os_optics.contracts.materials import GRADIENT_MEDIA, UniaxialMaterial

    scene = ProjectSnapshot.model_validate(project)
    components = {c.instance_id: c for c in scene.components}
    materials = {m.material_id: m for m in (*BUILTIN_MATERIALS, *scene.materials)}
    wave = float(_real(wavelength_nm, ()))
    start = components[source]
    if (not start.source or start.source.wavelength_nm != wave
            or start.source.medium != "air" or wave <= 0):
        raise ValueError("need a single matched source in air")
    pose = start.pose.to_pose()
    origin, axes = pose.translation, pose.rotation
    medium = "air"
    path = []

    def leg(name, point):
        nonlocal origin
        dx, dy, length = axes.T@(point-origin)
        if length <= 0 or np.hypot(dx, dy) > 1e-9:
            raise ValueError("need successive centered vertices in forward order")
        model = materials[medium]
        if isinstance(model, GRADIENT_MEDIA) or isinstance(model, UniaxialMaterial):
            raise ValueError("need uniform isotropic media")
        cfg = NumericalConfig()
        dispersion = group_dispersion(model, wave, cfg)
        ev = build_evaluator(model, cfg)
        if (dispersion is None or not dispersion.n_group or dispersion.n_group < 0
                or ev.absorption_at(wave) != 0 or ev.scattering_per_mm):
            raise ValueError("need transparent medium with supported group delay")
        origin = point
        row = dict(name=name, center_mm=point.tolist(), axes=axes.tolist(),
                   length_mm=float(length), medium=medium, n=dispersion.n,
                   delay_s=float(length*dispersion.n_group/299792458000))
        path.append(row)
        return row

    for key in train:
        c = components[key]
        p = c.pose.to_pose()
        z = p.rotation[:, 2]
        if not c.surfaces:
            raise ValueError("missing optical surface")
        for f in c.surfaces:
            offset, sign, radius, curvature = _vertex(f)
            a = f.interaction
            row = leg([key, f.surface_id], p.translation+offset*z)
            row.update(radius_mm=radius, kind=a.kind)
            axis = axes[:, 2]
            incidence = axis@z
            if a.kind == "mirror":
                if (sign != 1 or curvature or a.reflective_side != "positive"
                        or incidence >= -1e-10 or a.phases or a.scatter
                        or f.medium_positive != medium):
                    raise ValueError("need front illumination on a flat mirror")
                coating = a.coating
                if coating:
                    if (coating.kind != "constant" or coating.declared_validity is not None
                            or not coating.valid_wavelength_nm[0] <= wave <= coating.valid_wavelength_nm[1]
                            or np.degrees(np.arccos(min(1., -incidence))) > coating.max_aoi_deg):
                        raise ValueError("unsupported mirror coating or incidence")
                    rs, rp = coating.reflectance_s, coating.reflectance_p
                else:
                    rs = rp = 1.
                s = axes[:, :2].T@np.cross(axis, z)
                if np.linalg.norm(s) < 1e-10:
                    s = np.array([0., 1.])
                s /= np.linalg.norm(s)
                ss = np.outer(s, s)
                # A reflected frame flips handedness. The physical p axis flips too.
                op = (ss*np.sqrt(rs)*np.exp(1j*a.phase_s_rad)
                      -(np.eye(2)-ss)*np.sqrt(rp)*np.exp(1j*a.phase_p_rad))
                row.update(operator=_pairs(op), slope=(axes[:, :2].T@z/incidence).tolist())
                axes = (np.eye(3)-2*np.outer(z, z))@axes
            elif a.kind == "refract":
                if (np.linalg.norm(axis-z) > 1e-9 or a.coating or a.trace_fresnel_reflection
                        or a.scatter or a.diffractive or a.phases):
                    raise ValueError("need axial uncoated single-pass refraction")
                before, after = f.medium_positive, f.medium_negative
                if sign > 0:
                    before, after = after, before
                if before != medium:
                    raise ValueError("inconsistent refracting media")
                row.update(curvature_mm_inv=curvature)
                medium = after
            else:
                raise ValueError("select mirrors and refracting surfaces only")
    detector = {d.observation_id: d for d in scene.observations}[observation]
    p = detector.pose.to_pose()
    point, rotation = p.translation, p.rotation
    if detector.device_id is not None:
        parent = components[detector.device_id].pose.to_pose()
        point = parent.translation+parent.rotation@point
        rotation = parent.rotation@rotation
    if (medium != detector.medium or np.linalg.norm(rotation[:, 2]-axes[:, 2]) > 1e-9
            or detector.acceptance_half_angle_deg is not None or detector.detection):
        raise ValueError("need matched axial observation without electronics or angle filter")
    leg(observation, point).update(kind="receiver", radius_mm=_circle(detector.aperture),
                                  native_axes=rotation.tolist())
    return dict(path=path, delay_s=sum(row["delay_s"] for row in path),
                optical_length_mm=sum(row["length_mm"]*row["n"] for row in path))


def _power(field):
    return float(np.vdot(field, field).real)


def _flux(spectrum, uv, cosine):
    """Normal time-averaged watts per pixel from all coherent FFT pairs."""
    direction = np.dstack([uv, cosine])
    basis = _transport(direction, np.eye(3), cosine)
    e = np.einsum("...ij,...j->...i", basis, spectrum)
    e /= np.sqrt(np.where(cosine > 0, cosine, 1.))[..., None]
    e, h = [np.fft.ifft2(v, axes=(0, 1), norm="ortho") for v in (e, np.cross(direction, e))]
    return np.cross(e, h.conj())[..., 2].real


def solve(*, field_sqrt_W, pitch_nm, wavelength_nm, **route):
    """March a coherent [y,x,2] packet in a reflected source frame."""
    if np.ndim(field_sqrt_W) != 4:
        raise ValueError("need two polarizations per pixel")
    ny, nx = np.shape(field_sqrt_W)[:2]
    field = _complex(field_sqrt_W, (ny, nx, 2))
    pitch = float(_real(pitch_nm, ()))
    if pitch <= 0 or min(nx, ny) < 1:
        raise ValueError("need positive dimensions")
    report = register(**route, wavelength_nm=wavelength_nm)
    x, y = np.meshgrid(*[(np.arange(k)-(k-1)/2)*pitch for k in (nx, ny)])
    r2 = x*x+y*y
    freq = np.stack(np.meshgrid(*[np.fft.fftfreq(k, pitch) for k in (nx, ny)]), axis=-1)
    incident = _power(field)
    for j, row in enumerate(report["path"]):
        n = row["n"]
        uv = freq*(wavelength_nm/n)
        cosine = np.sqrt(np.maximum(1.-(uv**2).sum(axis=-1), 0.))
        spectrum = np.fft.fft2(field, axes=(0, 1), norm="ortho")
        rejected = _power(spectrum[cosine == 0])
        phase = (2j*np.pi*n*row["length_mm"]*1e6/wavelength_nm)*cosine
        spectrum *= np.where(cosine > 0, np.exp(phase), 0.)[..., None]
        field = np.fft.ifft2(spectrum, axes=(0, 1), norm="ortho")
        radius = row["radius_mm"]
        aperture = r2
        if row["kind"] == "mirror":
            a, b = row["slope"]
            aperture = r2+(a*x+b*y)**2
        clear = np.ones_like(x, bool) if radius is None else aperture <= (radius*1e6)**2
        row.update(rejected_W=rejected, clipped_W=_power(field[~clear]))
        field[~clear] = 0
        before = _power(field)
        if row["kind"] == "mirror":
            field = field@_complex(row["operator"], (2, 2)).T
        elif row["kind"] == "refract":
            other = report["path"][j+1]["n"]
            phase = np.pi*(n-other)*r2*row["curvature_mm_inv"]/(1e6*wavelength_nm)
            field *= (2*np.sqrt(n*other)/(n+other)*np.exp(1j*phase))[..., None]
        else:
            flux = _flux(spectrum, uv, cosine)
            report.update(normal_W=flux.tolist(), intercepted_W=float(flux[clear].sum()),
                          outside_W=float(flux[~clear].sum()))
        row.update(diverted_W=before-_power(field), output_W=_power(field))
    return dict(report, field_sqrt_W=_pairs(field), input_W=incident,
                retained_W=_power(field), deficit_W=incident-_power(field))


def bench(*, launch, collect, routing, pitch_nm, wavelength_nm, **route):
    """Reduce to source and receiver modes, plus a passive output coupler."""
    def basis(modes):
        return _window([0, 0, 0], np.eye(3), pitch_nm, modes)["basis"]

    basis(launch)
    output = basis(collect)
    if np.shape(launch)[1:] != np.shape(collect)[1:]:
        raise ValueError("need one common lattice")
    n, m = len(launch), len(collect)
    splitter = _complex(routing, (n+m, m))
    if np.linalg.norm(splitter, 2) > 1+1e-12:
        raise ValueError("active routing")
    columns, paths = [], []
    for mode in launch:
        response = solve(field_sqrt_W=mode, pitch_nm=pitch_nm,
                         wavelength_nm=wavelength_nm, **route)
        field = _complex(response["field_sqrt_W"], np.shape(mode)[:-1])
        columns.append(output.conj().T@field.ravel())
        paths.append(response["path"])
    transfer = splitter@np.stack(columns, axis=1)
    relay = dict(matrix=_pairs(transfer), delay_s=response["delay_s"], wavelength_nm=wavelength_nm,
                 column_paths=paths, pitch_nm=pitch_nm,
                 optical_length_mm=response["optical_length_mm"])
    return dict(windows=[dict(modes=launch), dict(modes=collect)],
                wavelength_nm=wavelength_nm, relay=relay)


def receive(bench, drive, history, time_s):
    """Piecewise linear interpolation of complex envelopes, zero prehistory."""
    if set(bench) != {"windows", "wavelength_nm", "relay"}:
        raise ValueError("relay replaces other bench options")
    relay = bench["relay"]
    launch, detector = bench["windows"]
    n = len(launch["modes"])
    transfer = _complex(relay["matrix"], (len(drive), n))
    delay = float(_real(relay["delay_s"], ()))
    if (delay <= 0 or bench["wavelength_nm"] != relay["wavelength_nm"]
            or len(detector["modes"])+n != len(drive) or np.any(drive[n:])
            or np.linalg.norm(transfer, 2) > 1+1e-10):
        raise ValueError("need a passive relay driven only at launch")
    amplitude = drive[:n]
    if time_s:
        target = time_s-delay
        if target <= 0:
            amplitude = np.zeros_like(amplitude)
        else:
            for step in reversed(history):
                if step["time_s"] <= target:
                    earlier = _complex(step["bench"]["emitted"], (n,))
                    amplitude = earlier+(amplitude-earlier)*(
                        (target-step["time_s"])/(time_s-step["time_s"]))
                    break
                amplitude = _complex(step["bench"]["emitted"], (n,))
                time_s = step["time_s"]
    out = transfer@amplitude
    return dict(status="solved", received=_pairs(out), emitted=_pairs(drive[:n]),
                delayed_drive=_pairs(amplitude), delay_s=delay,
                uncollected_W=_power(amplitude)-_power(out))


if __name__ == "__main__":
    action = bench if sys.argv[1:] == ["--bench"] else solve
    print(json.dumps(action(**json.load(sys.stdin)), allow_nan=False))
