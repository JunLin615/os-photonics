"""Reciprocal vector diffraction between posed windows and two-sided screens."""
import json
import sys

import numpy as np

from . import port_load
from .port_receiver import _frequency
from .space_bend import _axes
from .space_guide import _real, _complex, _pairs
from .space_link import _power


def _window(center_nm, axes, pitch_nm, modes):
    if np.ndim(modes) != 5:
        raise ValueError("need positive pitch and [mode,y,x,pol,re/im]")
    n, ny, nx = np.shape(modes)[:3]
    if not min(n, ny, nx):
        raise ValueError("empty window")
    u = _complex(modes, (n, ny, nx, 2)).reshape(n, -1).T
    if np.linalg.norm(u.conj().T@u-np.eye(n)) > 1e-10:
        raise ValueError("nonorthogonal power waves")
    return _pane(center_nm, axes, pitch_nm, nx, ny, u)


def _pane(center_nm, axes, pitch_nm, nx, ny, u):
    frame = _axes(axes)
    center = _real(center_nm, (3,))
    pitch = float(_real(pitch_nm, ()))
    if pitch <= 0:
        raise ValueError("need positive pitch")
    xy = np.meshgrid(*[(np.arange(k)-(k-1)/2)*pitch for k in (nx, ny)])
    points = center+np.stack(xy, axis=-1).reshape(-1, 2)@frame[:, :2].T
    return dict(frame=frame, center=center, points=points, pitch=pitch, basis=u,
                half=pitch*np.array([nx, ny])/2, shape=(ny, nx, 2))


def _inside(points, w):
    xy = (points-w["center"])@w["frame"][:, :2]
    return ((xy >= -w["half"]) & (xy < w["half"])).all(axis=-1)


def _transport(d, frame, cosine):
    # Shortest rotation of both transverse axes from local +z onto d.
    correction = (d+frame[:, 2])/(1+cosine[..., None])
    return frame[:, :2]-correction[..., None]*(d@frame[:, :2])[..., None, :]


def _pair(windows, i, j, wave, tile, *, directions=False):
    """Yield receiver/source pixel blocks. Reverse field map uses transpose."""
    a, b = windows[i], windows[j]
    for start in range(0, len(a["points"]), tile):
        x = a["points"][start:start+tile]
        for stop in range(0, len(b["points"]), tile):
            y = b["points"][stop:stop+tile]
            delta = y[:, None]-x
            distance = np.linalg.norm(delta, axis=-1)
            valid = distance > 0
            r = np.where(valid, distance, 1)
            d = delta/r[..., None]
            ci = np.maximum(d@a["frame"][:, 2], 0)
            cj = np.maximum(-d@b["frame"][:, 2], 0)
            valid &= (ci > 0) & (cj > 0)
            valid &= a["owned"][start:start+len(x)] & b["owned"][stop:stop+len(y), None]
            for k, w in enumerate(windows):
                if k in (i, j):
                    continue
                n = w["frame"][:, 2]
                den = delta@n
                t = np.divide((w["center"]-x)@n, den, where=den != 0, out=np.zeros_like(den))
                hit = (t > 1e-12) & (t < 1-1e-12)
                valid &= ~(hit & _inside(x+np.where(hit, t, 0)[..., None]*delta, w))
            if not valid.any():
                continue
            # Midpoint area weights for sqrt(W) pixel waves.
            g = (a["pitch"]*b["pitch"]*np.sqrt(ci*cj)*np.exp(2j*np.pi*r/wave)
                 / (1j*wave*r))
            p = _transport(d, a["frame"], ci)
            q = _transport(-d, b["frame"], cj)
            kernel = (q.swapaxes(-1,-2)@p)*np.where(valid, g, 0)[..., None, None]
            result = (slice(2*start, 2*(start+len(x))), slice(2*stop, 2*(stop+len(y))),
                   kernel.transpose(0, 2, 1, 3).reshape(2*len(y), 2*len(x)))
            yield result+(d, valid) if directions else result


def _splitter(component, spec, wavelength_nm):
    """Symmetric splitter on a central rectangular patch of a native optic."""
    if (len(component.surfaces) != 1 or "offset_mm" in spec or "local_axes" in spec):
        raise ValueError("need a single centered splitter")
    face = component.surfaces[0]
    if (face.geometry != "plane" or face.origin_mm != (0,0,0) or face.normal != (0,0,1)
            or face.medium_positive != "air" or face.medium_negative != "air"
            or face.holes or face.interaction.kind != "beam_splitter"):
        raise ValueError("need an air splitter at the local xy plane")
    aperture = face.aperture
    radius = np.linalg.norm(_real(spec["shape"], (2,)))*float(_real(spec["pitch_nm"], ()))/2e6
    if aperture and (aperture.shape != "circle" or aperture.obstruction_radius_mm
                     or aperture.center_offset_mm != (0,0) or radius > aperture.radius_mm):
        raise ValueError("need a patch inside the clear centered circle")
    interaction = face.interaction
    coating = interaction.coating
    if spec["scattering"] == "splitter":
        chief = spec.pop("chief_local")
        nx, ny = spec["shape"]
        shape = () if np.ndim(chief) == 1 else (ny, nx)
        direction = _real(chief, (*shape, 3)).reshape(-1, 3)
        op = _oblique(interaction, component.instance_id, wavelength_nm, direction)
        return _pairs(op.reshape(*shape, 4, 4))
    if spec["scattering"] == "directional":
        return dict(splitter=interaction.model_dump(mode="json", by_alias=True),
                    location=component.instance_id)
    if (interaction.phases is not None or coating.kind != "constant"
            or coating.declared_validity is not None or coating.max_aoi_deg != 90
            or coating.reflectance_s != coating.reflectance_p
            or coating.transmittance_s != coating.transmittance_p):
        raise ValueError("need a constant nonpolarizing splitter with scalar phases")
    lo, hi = coating.valid_wavelength_nm
    if wavelength_nm is None or not lo <= float(_real(wavelength_nm, ())) <= hi:
        raise ValueError("need wavelength in coating band")
    # The native p sign on reflection cancels the reflected p-axis
    # reversal at normal incidence in our common tangential basis.
    r = np.sqrt(coating.reflectance_s)*np.exp(1j*interaction.reflection_phase_rad)
    t = np.sqrt(coating.transmittance_s)*np.exp(1j*interaction.transmission_phase_rad)
    return _pairs(np.kron([[r,t],[t,r]], np.eye(2)))


def _oblique(interaction, location, wavelength_nm, direction, *, axial=False):
    from os_optics.config import NumericalConfig
    from os_optics.optics.materials.coatings import CoatingEvaluator
    from os_optics.optics.polarization.phases import PhaseEvaluator, splitter_amplitudes

    wave = float(_real(wavelength_nm, ()))
    u = np.linalg.norm(direction[:, :2], axis=1)
    if (np.max(abs(np.linalg.norm(direction, axis=1)-1)) > 1e-10
            or (not axial and np.any(u == 0)) or np.any(direction[:, 2] == 0)):
        raise ValueError("need oblique unit chief ray in native local axes")
    angle = np.degrees(np.arctan2(u, abs(direction[:, 2])))
    cfg = NumericalConfig()
    ev = CoatingEvaluator(interaction.coating, cfg)
    power = ev.coefficients(wave, angle, location=location)
    if power.issue is not None or not ev.in_declared_range(wave, angle, 1.).all():
        raise ValueError("chief outside native coating domain")
    phase = None
    if interaction.phases is not None:
        phase, issue = PhaseEvaluator(interaction.phases, cfg).at(wave, location=location)
        if issue is not None:
            raise ValueError("outside native splitter phase table")
    ts, tp, rs, rp = splitter_amplitudes(
        power.rs, power.rp, power.ts, power.tp,
        interaction.reflection_phase_rad, interaction.transmission_phase_rad, phase)
    # Minimal transport leaves the azimuthal s axis invariant. The radial
    # axis tracks p, with a sign change only for the reflected branch.
    radial = direction[:, :2]/np.where(u > 1e-12, u, 1.)[:, None]
    radial[u <= 1e-12] = [1, 0]
    pp = radial[:, :, None]*radial[:, None, :]
    ss = np.eye(2)-pp
    r = ss*rs[:, None, None]-pp*rp[:, None, None]
    t = ss*ts[:, None, None]+pp*tp[:, None, None]
    return np.block([[r,t],[t,r]])


def _lens(component, spec, wavelength_nm):
    """A sampled paraxial lens. The user supplies missing central phase."""
    if len(component.surfaces) != 1 or "offset_mm" in spec or "local_axes" in spec:
        raise ValueError("need one centered thin lens")
    face = component.surfaces[0]
    aperture = face.aperture
    lens = face.interaction
    if (face.geometry != "plane" or face.origin_mm != (0,0,0) or face.normal != (0,0,1)
            or face.medium_positive != "air" or face.medium_negative != "air" or face.holes
            or not aperture or aperture.shape != "circle" or aperture.center_offset_mm != (0,0)
            or lens.kind not in ("thin_lens", "tabulated_thin_lens")):
        raise ValueError("need an air thin lens with centered circular aperture")
    wave = float(_real(wavelength_nm, ()))
    if lens.kind == "tabulated_thin_lens":
        from os_optics.optics.surfaces.tabulated_lens import ThinLensTable, response_at
        if any(x is not None for x in (lens.max_field_angle_deg, lens.max_beam_radius_mm,
                                        lens.validated_polarizations, lens.supported_metrics)):
            raise ValueError("cannot validate restricted lens in pixel model")
        table = ThinLensTable(lens.wavelength_nm, lens.focal_length_mm, lens.transmittance,
                              lens.focal_interpolation, lens.transmittance_interpolation,
                              lens.point_tolerance)
        f, t, covered = response_at(table, wave)
        if not covered:
            raise ValueError("outside native lens band")
    else:
        f, t = lens.focal_length_mm, lens.transmittance
    piston = float(_real(spec.pop("piston_rad"), ()))
    pitch = float(_real(spec["pitch_nm"], ()))
    nx, ny = spec["shape"]
    if wave <= 0 or min(nx, ny)*pitch < 2e6*aperture.radius_mm:
        raise ValueError("need positive wavelength and patch spanning full lens aperture")
    x, y = [pitch*(np.arange(k)-(k-1)/2) for k in (nx, ny)]
    r2 = x*x+(y*y)[:, None]
    clear = (r2 <= (aperture.radius_mm*1e6)**2) & (r2 >= (aperture.obstruction_radius_mm*1e6)**2)
    scalar = clear*np.sqrt(t)*np.exp(1j*(piston-np.pi*r2/(wave*f*1e6)))
    return _pairs(scalar[..., None, None]*np.roll(np.eye(4), 2, axis=0))


def register(*, project, windows, screens=(), wavelength_nm=None):
    """Map local rectangular patches from OS Optics ProjectSnapshot poses."""
    from os_optics.contracts import ProjectSnapshot

    scene = ProjectSnapshot.model_validate(project)
    lookup = {("component", c.instance_id): c for c in scene.components}
    lookup.update({("observation", c.observation_id): c for c in scene.observations})

    def pose(spec):
        w = dict(spec)
        key = tuple(w.pop("anchor"))
        if key not in lookup or "axes" in w or "center_nm" in w:
            raise ValueError("need one native component or observation anchor")
        if isinstance(w.get("scattering"), str):
            if key[0] != "component" or w["scattering"] not in ("npbs", "splitter", "directional", "thin_lens"):
                raise ValueError("need a native splitter or lens component")
            builder = _lens if w["scattering"] == "thin_lens" else _splitter
            w["scattering"] = builder(lookup[key], w, wavelength_nm)
        p = lookup[key].pose.to_pose()
        offset = _real(w.pop("offset_mm", [0]*3), (3,))
        axes = p.rotation@_axes(w.pop("local_axes", np.eye(3)))
        return dict(w, center_nm=((p.translation+p.rotation@offset)*1e6).tolist(),
                    axes=axes.tolist())

    return dict(windows=list(map(pose, windows)), screens=list(map(pose, screens)))


def _screen(center_nm, axes, pitch_nm, shape, scattering, *, dense):
    nx, ny = shape
    if any(type(k) is not int or k < 1 for k in shape):
        raise ValueError("screen shape must be two positive pixel counts")
    if isinstance(scattering, dict):
        from os_optics.contracts.optics import BeamSplitterInteraction
        if dense or set(scattering) != {"splitter", "location"}:
            raise ValueError("directional splitter requires iteration")
        front = _pane(center_nm, axes, pitch_nm, nx, ny, None)
        front["angular"] = BeamSplitterInteraction.model_validate(scattering["splitter"])
        front["location"] = scattering["location"]
        back = dict(front, frame=front["frame"]*[1,1,-1])
        return front, back, None
    if np.ndim(scattering) == 3:
        s = np.broadcast_to(_complex(scattering, (4, 4)), (ny, nx, 4, 4))
    else:
        s = _complex(scattering, (ny, nx, 4, 4))
    if np.linalg.norm(s, 2, axis=(-2,-1)).max() > 1+1e-10:
        raise ValueError("active screen")
    # Keep identical x,y and indexing on both faces. Only the outward
    # direction in the transport formula changes sign.
    front = _pane(center_nm, axes, pitch_nm, nx, ny, np.eye(2*nx*ny) if dense else None)
    back = dict(front, frame=front["frame"]*[1,1,-1])
    return front, back, s.reshape(-1, 4, 4)


def _close(panes, operators, matrix, n):
    # S acts per pixel on [+x,+y,-x,-y] in the common tangential basis.
    # Form S P directly in row blocks without a global screen matrix.
    blocks = []
    for i, op in enumerate(operators):
        a, b = panes[2*i:2*i+2]
        inputs = np.concatenate([w["field"].reshape(len(op), 2, -1) for w in (a,b)], axis=1)
        outputs = (op@inputs).reshape(len(op), 2, 2, -1)
        blocks.extend(outputs[:, j].reshape(-1, matrix.shape[1]) for j in range(2))
    feedback = np.vstack(blocks)
    loop = np.eye(len(feedback))-feedback[:, n:]
    if np.linalg.matrix_rank(loop) < len(loop):
        return None
    response = np.linalg.solve(loop, feedback[:, :n])
    return response, float(np.linalg.cond(loop)), loop@response-feedback[:, :n]


def _scene(windows, wavelength_nm, tile, screens, dense):
    wave = float(_real(wavelength_nm, ()))
    if wave <= 0 or not windows or len(windows)+len(screens) < 2 or type(tile) is not int or tile < 1:
        raise ValueError("need positive wavelength, tile, a window and a second surface")
    panes = []
    for w in windows:
        if dense or "modes" in w:
            panes.append(_window(**w))
        else:
            pixel_window = dict(w)
            nx, ny = pixel_window.pop("shape")
            if any(type(k) is not int or k < 1 for k in (nx, ny)):
                raise ValueError("need positive pixel counts")
            panes.append(_pane(**pixel_window, nx=nx, ny=ny,
                               u=np.empty((2*nx*ny, 0), complex)))
    n = sum(w["basis"].shape[1] for w in panes)
    operators = []
    for spec in screens:
        a, b, op = _screen(**spec, dense=dense)
        panes.extend([a, b])
        operators.append(op)
    for i, w in enumerate(panes):
        w["owned"] = np.ones(len(w["points"]), bool)
        for earlier in panes[:i]:
            if w["points"] is earlier["points"]:
                continue
            normal = earlier["frame"][:, 2]
            if (np.linalg.norm(np.cross(normal, w["frame"][:, 2])) < 1e-12
                    and abs((w["center"]-earlier["center"])@normal) < 1e-12*wave):
                w["owned"] &= ~_inside(w["points"], earlier)
    return wave, panes, operators, n


def _build(windows, wavelength_nm, tile=64, screens=()):
    wave, panes, operators, n = _scene(windows, wavelength_nm, tile, screens, True)
    size = sum(w["basis"].shape[1] for w in panes)
    offset = 0
    for i, w in enumerate(panes):
        u = w["basis"]
        w["cols"] = slice(offset, offset+u.shape[1])
        offset += u.shape[1]
        w["field"] = np.zeros((len(u), size), complex)
        for j, v in enumerate(panes[:i]):
            if w["points"] is v["points"]:
                continue
            for x, y, kernel in _pair(panes, j, i, wave, tile):
                w["field"][y, v["cols"]] += kernel@v["basis"][x]
                v["field"][x, w["cols"]] += kernel.T@u[y]
    matrix = np.vstack([w["basis"].T@w["field"] for w in panes])
    gram = sum(w["field"].conj().T@w["field"] for w in panes)
    gain = float(np.linalg.eigvalsh(gram)[-1])
    external = panes[:len(windows)]
    internal = panes[len(windows):]
    if internal:
        if gain > 1+1e-10:
            return None, gain, None
        closed = _close(internal, operators, matrix, n)
        if closed is None:
            return None, gain, None
        response, condition, residual = closed
        matrix = matrix[:n, :n]+matrix[:n, n:]@response

    def audit(outgoing, samples=False):
        rows = []
        total = _power(outgoing)
        extra = {}
        if internal:
            emitted = np.concatenate([outgoing, response@outgoing])
            surfaces = []
            for a, b in zip(internal[::2], internal[1::2]):
                incoming = np.stack([w["field"]@emitted for w in (a,b)])
                leaving = np.stack([emitted[w["cols"]] for w in (a,b)])
                item = dict(incident_W=[_power(v) for v in incoming],
                            outgoing_W=[_power(v) for v in leaving],
                            deficit_W=_power(incoming)-_power(leaving),
                            shadowed_coplanar_pixels=int(sum(~a["owned"])))
                if samples:
                    item.update(incident_sqrt_W=_pairs(incoming.reshape(2,*a["shape"])),
                                outgoing_sqrt_W=_pairs(leaving.reshape(2,*a["shape"])))
                surfaces.append(item)
            extra.update(screens=surfaces, screen_condition=condition,
                         screen_residual_sqrt_W=float(np.linalg.norm(residual@outgoing)),
                         screen_deficit_W=sum(v["deficit_W"] for v in surfaces))
            outgoing = emitted
        for w in external:
            field = w["field"]@outgoing
            modes = w["basis"].T@field
            row = dict(intercepted_W=_power(field), received=_pairs(modes),
                       unresolved_mode_W=_power(field)-_power(modes),
                       shadowed_coplanar_pixels=int(sum(~w["owned"])))
            if samples:
                row["field_sqrt_W"] = _pairs(field.reshape(w["shape"]))
            rows.append(row)
        return dict(windows=rows, emitted_W=total, absorbed_W=None, max_intercept_fraction=gain,
                    uncaptured_W=total-sum(row["intercepted_W"] for row in rows)
                    -extra.get("screen_deficit_W", 0), **extra)

    return matrix, gain, audit


def _return(n, wavelength_nm, returns, network):
    reg = None
    if network is not None:
        if returns is not None:
            raise ValueError("choose one return operator")
        link = network["link"]
        tol = float(_real(network["tolerance_nm"], ()))
        reg = dict(channels=network["channels"], reference_planes_nm=[0]*n, tolerance_nm=tol)
        if abs(float(299792458000000000/_frequency(link["frequency_Hz"]))-wavelength_nm) > tol:
            raise ValueError("native wavelength mismatch")
        model = port_load.optics(networks=[link], **reg)
        if model["uncovered"]:
            return None, model["uncovered"]
        returns = model["samples"][0]["S"]
    r = None if returns is None else _complex(returns, (n, n))
    if r is not None and np.linalg.norm(r, 2) > 1+1e-10:
        raise ValueError("active return")
    return r, reg


def solve(*, windows, wavelength_nm, drive, returns=None, network=None, tile=64, samples=False,
          screens=(), project=None, iteration=None, illumination=None):
    """Solve b=drive+R S b, where S maps emitted modes b to received modes."""
    if project is not None:
        poses = register(project=project, windows=windows, screens=screens,
                         wavelength_nm=wavelength_nm)
        windows, screens = poses["windows"], poses["screens"]
    if iteration is not None:
        from .space_iterative import run
        return run(windows, wavelength_nm, tile, screens, drive, returns, network,
                   samples, illumination, **iteration)
    if illumination is not None:
        raise ValueError("pixel illumination requires iteration")
    s, gain, audit = _build(windows, wavelength_nm, tile, screens)
    if s is None:
        return dict(status="unresolved_interception" if gain > 1+1e-10 else "unresolved_return",
                    max_intercept_fraction=gain, wavelength_nm=wavelength_nm)
    n = len(s)
    source = _complex(drive, (n,))
    base = dict(wavelength_nm=wavelength_nm, phase="exp(-iwt)", power_unit="W",
                S=_pairs(s), max_intercept_fraction=gain)
    if gain > 1+1e-10:
        return dict(base, status="unresolved_interception")
    r, reg = _return(n, wavelength_nm, returns, network)
    if network is not None and r is None:
        return dict(base, status="unresolved_return", gaps=reg)
    if r is None:
        r = np.zeros_like(s)
    loop = np.eye(n)-r@s
    if np.linalg.matrix_rank(loop) < n:
        return dict(base, status="unresolved_return")
    b = np.linalg.solve(loop, source)
    a = s@b
    if network is not None:
        base["native"] = port_load.trace(network=network["link"], outgoing=_pairs(a), **reg)
    base.update(audit(b, samples))
    return dict(base, status="solved", emitted=_pairs(b), received=_pairs(a),
                condition=float(np.linalg.cond(loop)), residual_sqrt_W=float(np.linalg.norm(loop@b-source)),
                net_drive_W=_power(b)-_power(r@a), unreturned_W=_power(a)-_power(r@a))


def example():
    """One tilted receiver and one fully shadowed receiver."""
    def window(center, axes):
        return dict(center_nm=center, axes=axes, pitch_nm=500,
                    modes=_pairs(np.array([[[[1, 0]]]], complex)))

    return dict(wavelength_nm=1000, windows=[
        window([0,0,0], np.eye(3).tolist()),
        window([0,0,10000], [[.8,0,.6],[0,-1,0],[.6,0,-.8]]),
        window([0,0,20000], np.diag([1,-1,-1]).tolist())],
        drive=[[1,0],[0,0],[0,0]], returns=_pairs(.5*np.eye(3)), samples=True)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
