"""Finite nonaligned stripes over a stratified half-space, exp(-iωt)."""
import json
import math
import sys

from . import open3d, yee_layers, yee_stack
from .rcwa import _fourier, _index, _pairs, _real, np
from .rcwa_receiver import _axis


def example():
    return dict(source="synthetic split stripe", wavelength_nm=600, pitch_nm=40,
                period_nm=75, periods=2, length_y_nm=51, angle_deg=25, azimuth_deg=30,
                layers=[dict(thickness_nm=27, shift_nm=-9, segments=[[31, [1.6, .03]], [44, 1]]),
                        dict(thickness_nm=19, segments=[[75, [1.25, .01]]])],
                support=[dict(cells=2, epsilon_r=1.69), dict(epsilon_r=2.25)],
                probes=[[1, 0, -3], [1, 0, 3]], jones=[[.6, 0], [0, .8]],
                irradiance_W_m2=1e6)


def _split(a, b, h):
    for i in range(math.floor(a/h), math.ceil(b/h)):
        lo, hi = max(a, i*h), min(b, (i+1)*h)
        if hi > lo:
            yield i, lo, hi


def _parts(layers, period, periods, length, h, gap):
    if not layers or type(periods) is not int or not 1 <= periods <= 128:
        raise ValueError("require layers and 1–128 periods")
    depth = math.fsum(_real(l["thickness_nm"]) for l in layers)
    if max(periods*period, length, depth+gap) > 12*h:
        raise ValueError("patch extent including gap exceeds 12 pitches")
    # xyz indices are relative to the first support plane. Deposit backwards
    # through z so that the last material touches the plane for zero gap.
    offset = np.array([-(periods//2+.5)*period, -length/2, depth+gap])
    pieces, cells = [], {}
    top = -gap
    for j in reversed(range(len(layers))):
        layer = layers[j]
        _fourier(layer, period, np.array([0]))
        top, bottom = top-layer["thickness_nm"], top
        left = layer.get("shift_nm", 0) % period
        for k, (width, n) in enumerate(layer["segments"]):
            for wrap in (0, period):
                a, b = max(0, left-wrap), min(period, left+width-wrap)
                if a >= b:
                    continue
                for p in range(periods):
                    for i, x, X in _split(a+p*period, b+p*period, h):
                        for m, y, Y in _split(0, length, h):
                            for l, z, Z in _split(top, bottom, h):
                                index = cells.setdefault((i, m, l), len(cells))
                                if len(cells) > 128 or len(pieces) >= 8192:
                                    raise ValueError("dense limit 128 cells and 8192 pieces")
                                pieces.append(dict(cell=index, period=p, layer=j, segment=k,
                                                   low_nm=(offset+[x,y,z]).tolist(),
                                                   high_nm=(offset+[X,Y,Z]).tolist(),
                                                   volume_nm3=(X-x)*(Y-y)*(Z-z)))
            left += width
    return pieces, cells, offset


def _plane(t, q, basis, support, z0, end):
    _, _, r, pb, qb, trans, _, _ = yee_layers.waves(t, np.sum((2*np.sin(q[:2]/2))**2), support)
    reflected = basis * np.array([[1], [1], [-1]]) * r[::-1]
    transmitted = basis*trans[::-1]
    transmitted[2] *= 2*np.sin(q[2]/2)/pb

    def field(pos, axis, below):
        phase = pos[:, :2] @ q[:2]+z0*q[2]
        if below:
            return transmitted[axis]*np.exp(1j*(phase+(pos[:, 2]-end)*qb))[:, None]
        step = (pos[:, 2]-z0)*q[2]
        return (basis[axis]*np.exp(1j*(phase+step))[:, None]
                + reflected[axis]*np.exp(1j*(phase-step))[:, None])
    return field, r[::-1], trans[::-1]


def _probe(link, keys, moment, plane, point, origin, t, below, drive, h):
    target = list(open3d._edges(point))
    pos, axis = map(np.array, zip(*target))
    direct = plane(pos/2+origin, axis, below)
    scattered = (link.substrate if below else link)(keys, target, moment)
    row = dict(xyz_nm=((origin+point)*h).tolist(), side="substrate" if below else "vacuum")
    states = {}
    for name, field in (("background", direct), ("scattered", scattered), ("total", direct+scattered)):
        e, b = [np.column_stack([open3d._center(col, t)[j][0] for col in field.T])
                for j in range(2)]
        states[name] = np.cross(e @ drive, (b @ drive).conj()).real
        row[name] = dict(E=_pairs(e), Z0H=_pairs(b), flux_ratio=states[name].tolist())
    row["interference_flux_ratio"] = (states["total"]-states["background"]-states["scattered"]).tolist()
    return row


def _far(t, h, pos, axis, moment, rays, support, z0):
    # Backward radiation plus the reflection of the forward radiation.
    mirror = rays*[1, 1, -1]
    az = np.arctan2(rays[:, 1], rays[:, 0])
    s = np.column_stack((-np.sin(az), np.cos(az), np.zeros_like(az)))
    p = np.cross(s, mirror)
    r = yee_layers.waves(t, t*t*(1-rays[:, 2]**2), support)[2]
    phase = np.exp(4j*z0*np.arcsin(t*mirror[:, 2]/2))
    def column(m):
        direct = open3d._radiate(t, h, pos, axis, m, rays, complex_field=True)
        forward = open3d._radiate(t, h, pos, axis, m, mirror, complex_field=True)
        back = sum(v*(c*phase*(v*forward).sum(axis=1))[:, None] for v,c in zip((s,p),r))
        return direct+back*[1, 1, -1]
    return np.stack([column(m) for m in moment.T], axis=-1)


def _power(v):
    # Recover the Hermitian form from p, s, p+s and p+i*s.
    a, b, c, d = v
    z = ((c-a-b)-1j*(d-a-b))/2
    return np.array([[a, z], [z.conjugate(), b]])


def solve(*, source, wavelength_nm, pitch_nm, layers, period_nm, periods, length_y_nm,
          support, jones, irradiance_W_m2, gap_nm=0, probes=(), rays=((0, 0, -1),), angle_deg=0,
          azimuth_deg=0, nodes=24, rtol=.001):
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    h = _real(pitch_nm)
    t = 2*math.pi*h/_real(wavelength_nm)
    if (not isinstance(source, str) or not source.strip() or not .15 <= t <= 1
            or t*math.sqrt(yee_layers.check(support)) >= 1.9
            or sum(l["cells"] for l in support[:-1]) > 512
            or type(nodes) is not int or not 12 <= nodes <= 48 or len(probes) > 32
            or abs(_real(angle_deg, False)) >= 90 or _real(gap_nm, False) < 0):
        raise ValueError("invalid source, incidence, gap, lattice band or sampling budget")
    if not 1 <= len(rays) <= 512:
        raise ValueError("require 1–512 vacuum rays")
    samples = np.array([open3d._unit(ray) for ray in rays])
    if np.any(samples[:, 2] >= -1e-7):
        raise ValueError("only outgoing nongrazing vacuum rays")
    drive, intensity = _axis(jones), _real(irradiance_W_m2)
    _real(rtol)
    parts, cells, offset = _parts(layers, _real(period_nm), periods, _real(length_y_nm), h, gap_nm)
    origin = offset/h+.5
    z, end = -.5, -.5+sum(l["cells"] for l in support[:-1])
    for point in probes:
        if (len(point) != 3 or any(type(i) is not int for i in point)
                or not all(-12 <= i < 12 for i in point[:2])
                or not (-24 <= point[2] < min(c[2] for c in cells) or end < point[2] <= end+24)):
            raise ValueError("place integer probes above the patch or inside the substrate")
    keys = {}
    edges = np.array([[keys.setdefault(e, len(keys)) for e in open3d._edges(c)] for c in cells])
    if len(keys) > 640:
        raise ValueError("dense limit 640 edges")
    xyz, axis = map(np.array, zip(*keys))
    pos = xyz/2+origin
    ids = [p["cell"] for p in parts]
    contrasts = np.array([(_index(layers[p["layer"]]["segments"][p["segment"]][1])**2-1)
                          *p["volume_nm3"]/h**3 for p in parts])
    chi = np.zeros(len(keys), complex)
    np.add.at(chi, edges[ids], contrasts[:, None]/4)
    a, b = math.radians(angle_deg), math.radians(_real(azimuth_deg, False))
    s = np.array([-math.sin(b), math.cos(b), 0])
    direction = np.array([math.sin(a)*s[1], -math.sin(a)*s[0], math.cos(a)])
    basis = np.column_stack((np.cross(s, direction), s))
    q = 2*np.arcsin(t*direction/2)
    plane, r, trans = _plane(t, q, basis, support, offset[2]/h, origin[2]+end)
    incident = plane(pos, axis, False)

    def run(n):
        link = yee_stack._background(t, n, support, z)
        kernel = link(keys, keys, np.diag(chi))
        field = np.linalg.solve(np.eye(len(keys))-kernel, incident)
        moment = chi[:, None]*field
        work = incident.conj().T @ moment
        extinction = t*h*h*(work-work.conj().T)/(2j)
        local = field[edges[ids]]
        loss = (t*h*h*contrasts.imag[:, None, None]/4
                *(local.conj().transpose(0, 2, 1) @ local))
        columns = moment @ np.array([[1, 0, 1, 1], [0, 1, 1, 1j]])
        # Cancel the pulse work prefactor to get cross sections in nm².
        up, down, high, heat, modes, modal, _ = yee_stack._radiation(
            t, h, yee_stack.MU*yee_stack.C/2, n, support, z, keys, columns, True, [])
        scattering = _power(up+down+high+heat.sum(axis=0)+modal.sum(axis=0))
        balance = extinction-scattering-loss.sum(axis=0)
        watts = (drive.conj() @ loss @ drive).real*intensity*1e-18
        probes_out = [_probe(link, keys, moment, plane, p, origin, t, p[2] > end, drive, h)
                      for p in probes]
        data = dict(extinction_nm2=extinction, absorption_nm2=loss.sum(axis=0),
                    balance_nm2=balance, scattering_nm2=scattering,
                    vacuum_nm2=_power(up), substrate_nm2=_power(down), supercritical_nm2=_power(high),
                    support_loss_nm2=_power(heat.sum(axis=0)), guided_nm2=_power(modal.sum(axis=0)),
                    part_absorption_nm2=loss)
        amp = _far(t, h, pos, axis, moment, samples, support, offset[2]/h)
        report = dict(nodes=n, probes=probes_out, amplitude_nm=_pairs(amp), heat_W=watts.tolist(), guided_modes=modes,
                      residual=float(abs(field-incident-kernel@field).max()),
                      **{k:_pairs(v) for k,v in data.items()})
        return data, field, report, amp

    low, old, coarse, old_amp = run(nodes)
    high, field, fine, amp = run(2*nodes)
    scale = np.linalg.norm(high["scattering_nm2"]+high["absorption_nm2"], 2) or 1
    changes = {k:float(np.linalg.norm(v-low[k], 2, axis=(-2, -1)).max()/scale) for k,v in high.items()}
    changes.update(amplitude_nm=float(np.linalg.norm(amp-old_amp, 2, axis=(-2, -1)).max()/math.sqrt(scale)),
                   balance=float(np.linalg.norm(high["balance_nm2"], 2)/scale),
                   edge_E=float(abs(field-old).max()), residual=fine["residual"])
    changes["probe"] = max((float(abs(np.array(p["scattered"][k])-u["scattered"][k]).max())
                            for p,u in zip(coarse["probes"], fine["probes"])
                            for k in ("E", "Z0H", "flux_ratio")), default=0.)
    score = max(changes.values())
    report = dict(schema="os-photonics/rcwa-patch-stack/1", source=source, wavelength_nm=wavelength_nm,
                  pitch_nm=h, layers=layers, period_nm=period_nm, periods=periods, length_y_nm=length_y_nm,
                  support=support, gap_nm=gap_nm, probes=probes, rays=rays, angle_deg=angle_deg, azimuth_deg=azimuth_deg,
                  jones=jones, irradiance_W_m2=intensity, origin_nm=(origin*h).tolist(),
                  support_z_nm=offset[2], substrate_z_nm=(origin[2]+end)*h,
                  basis_ps=basis.T.tolist(), phase_step_rad=q.tolist(), reflection_ps=_pairs(r),
                  transmission_ps=_pairs(trans), cells=list(cells), parts=parts, edge_E=_pairs(field),
                  edge_axis=axis.tolist(), edge_xyz_nm=(pos*h).tolist(), coarse=coarse, fine=fine,
                  rtol=rtol, changes=changes, max_change=score, grid_refinement_verified=False,
                  status="within_tolerance" if score <= rtol else "unresolved")
    json.dumps(report, allow_nan=False)
    return report


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
