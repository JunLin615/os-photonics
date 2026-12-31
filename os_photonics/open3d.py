"""Infinite-lattice vector Maxwell scattering on a finite set of Yee edges."""
import itertools
import json
import math
import sys

try:
    import numpy as np
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    np = None


def _green(t, radius, n):
    # Outgoing (exp(-iwt)) resolvent. Deform each positive half interval
    # below its real axis. Even symmetry gives a cosine transform.
    x = np.pi*(np.arange(n)+.5)/n
    q = x-.65j*np.sin(x)
    weight = (1-.65j*np.cos(x))/n
    symbol = 4*np.sin(q/2)**2
    kernel = 1/(symbol[:, None, None]+symbol[:, None]+symbol-t*t)
    basis = weight*np.cos(np.arange(radius+1)[:, None]*q)
    for _ in range(3):
        kernel = np.tensordot(kernel, basis, axes=(0, 1))
    return kernel


def _dyadic(t, xyz2, axes, n, target=None, green=None):
    points, components = (xyz2, axes) if target is None else target
    delta = points[:, None]-xyz2
    g = _green(t, int(abs(delta).max())//2+2, n) if green is None else green
    unit = np.eye(3, dtype=int)
    def value(x):
        return g[tuple((abs(x)//2).transpose(2, 0, 1))]
    # Electric edge offsets in half-cells. The two staggered derivatives
    # together sample only integer offsets of the scalar Green function.
    a, b = unit[components, None], unit[None, axes]
    return (t*t*(components[:, None] == axes)*value(delta)
            + value(delta+a+b)-value(delta+a-b)-value(delta-a+b)+value(delta-a-b))


def _edges(p):
    for axis in range(3):
        for a, b in itertools.product((-1, 1), repeat=2):
            v = [2*i for i in p]
            v[(axis+1)%3] += a
            v[(axis+2)%3] += b
            yield tuple(v), axis


def _center(edge, t):
    # Edge order for E_i is (--,-+,+-,++) in transverse cyclic axes.
    f = edge.reshape(-1, 3, 2, 2)
    e = f.mean(axis=(2, 3))
    da = (f[:, :, 1, :]-f[:, :, 0, :]).mean(axis=2)
    db = (f[:, :, :, 1]-f[:, :, :, 0]).mean(axis=2)
    zh = (np.roll(db, 1, axis=1)-np.roll(da, -1, axis=1))/(1j*t)
    return e, zh


def _receive(t, h, xyz2, axes, chi, field, n, probes, e, q):
    # Evaluate outgoing fields on the twelve edges of each empty cell.
    points = np.array(probes)
    extent = max((points.max(axis=0)*2-xyz2.min(axis=0)).max(),
                 (xyz2.max(axis=0)-points.min(axis=0)*2).max())
    if extent > 25:
        raise ValueError("probe must be within 12 pitches per axis of every source center")
    g = _green(t, int(extent)//2+3, n)
    scattered, direct = [], []
    for i in range(0, len(probes), 8):
        edges = [edge for p in probes[i:i+8] for edge in _edges(p)]
        x, j = map(np.array, zip(*edges))
        scattered.append(_dyadic(t, xyz2, axes, n, (x, j), g) @ (field*chi))
        direct.append(e[j]*np.exp(.5j*(x @ q)))
    inc = _center(np.concatenate(direct), t)
    sca = _center(np.concatenate(scattered), t)
    total = tuple(a+b for a, b in zip(inc, sca))
    def report(pair):
        electric, magnetic = pair
        flux = np.cross(electric, magnetic.conj()).real
        def pack(v):
            return np.stack((v.real, v.imag), axis=-1).tolist()
        return dict(E=pack(electric), Z0H=pack(magnetic), flux=flux.tolist())
    return dict(xyz_nm=(points*h).tolist(), incident=report(inc),
                scattered=report(sca), total=report(total)), np.stack(sca)


def _radiate(t, h, positions, axes, polarization, rays):
    # Transform the exact lattice shell p_i=2sin(q_i/2)=t*u_i.
    q = 2*np.arcsin(t*rays/2)
    jac = 1/np.cos(q/2).prod(axis=1)
    moments = polarization[:, None]*np.eye(3)[axes]
    vector = np.empty((len(q), 3), complex)
    for i in range(0, len(q), 256):
        vector[i:i+256] = np.exp(-1j*(q[i:i+256] @ positions.T)) @ moments
    transverse = vector-rays*(vector*rays).sum(axis=1, keepdims=True)
    return (h*t*t/(4*np.pi))**2*jac*(abs(transverse)**2).sum(axis=1)


def _run(t, h, positions2, axes, chi, incident, cell_edges, loss, n, rays, detector):
    kernel = _dyadic(t, positions2, axes, n)
    system = np.eye(len(axes))-kernel*chi
    field = np.linalg.solve(system, incident)
    residual = float(np.max(abs(system @ field-incident)))
    moment = chi*field
    # Quarter of each edge dual volume lies inside each adjacent cube.
    absorption = t*h*h*loss*(abs(field[cell_edges])**2).sum(axis=1)/4
    extinction = t*h*h*np.vdot(incident, moment).imag
    mu, w = np.polynomial.legendre.leggauss(n//2)
    phi = np.arange(n)*2*np.pi/n
    x = np.sqrt(1-mu[:, None]**2)*np.exp(1j*phi)
    shell = np.stack((x.real, x.imag, np.broadcast_to(mu[:, None], x.shape)), axis=-1)
    intensity = _radiate(t, h, positions2/2, axes, moment, shell.reshape(-1, 3))
    scatter = (2*np.pi/n)*(w @ intensity.reshape(-1, n).sum(axis=1))
    differential = _radiate(t, h, positions2/2, axes, moment, rays)
    result = dict(nodes=n, residual=residual, extinction_nm2=float(extinction),
                  absorption_nm2=float(absorption.sum()), cell_absorption_nm2=absorption.tolist(),
                  scattering_nm2=float(scatter), differential_nm2_sr=differential.tolist(),
                  balance_nm2=float(extinction-absorption.sum()-scatter))
    if detector is not None:
        result["detection"] = _detect(detector, t, h, cell_edges, kernel, chi, incident, field, loss)
    return result, field


def _detect(detector, t, h, cell_edges, kernel, chi, incident, joint, loss):
    split, contrast, pixels, normal, irradiance = detector
    recv_chi = np.zeros_like(chi)
    np.add.at(recv_chi, cell_edges[split:], contrast[split:, None]/4)
    # Keep the same edge indexing even where contrast is zero. A shared
    # edge can carry contributions from both the object and receiver.
    identity = np.eye(len(chi))
    source = identity-kernel*(chi-recv_chi)
    blank = np.linalg.solve(source, incident)
    passive = identity-kernel*recv_chi
    rhs = np.column_stack((incident, blank))
    response = np.linalg.solve(passive, rhs)
    bare, one_way = response.T
    residual = max(np.max(abs(source @ blank-incident)), np.max(abs(passive @ response-rhs)))
    unit = irradiance*(h*1e-9)**2
    def absorbed(f, sl):
        return unit*t*loss[sl]*(abs(f[cell_edges[sl]])**2).sum(axis=1)/4
    def flux(f):
        e, zh = _center(f[cell_edges[pixels]], t)
        return unit*(np.cross(e, zh.conj()).real @ normal)
    inc, sca, total = map(flux, (incident, blank-incident, blank))
    plane = dict(incident_W=float(inc.sum()), scattered_W=float(sca.sum()),
                 interference_W=float((total-inc-sca).sum()), total_W=float(total.sum()),
                 pixel_W=total.tolist())
    obj = slice(None, split)
    rec = slice(split, None)
    isolated = absorbed(blank, obj)
    coupled = absorbed(joint, obj)
    ref = absorbed(bare, rec)
    forward = absorbed(one_way, rec)
    received = absorbed(joint, rec)
    return dict(blank_plane=plane, object_alone_W=float(isolated.sum()),
                object_coupled_W=float(coupled.sum()), object_change_W=float((coupled-isolated).sum()),
                receiver_alone_W=float(ref.sum()), one_way_W=float(forward.sum()),
                received_W=float(received.sum()), feedback_W=float((received-forward).sum()),
                cell_received_W=received.tolist(), cell_one_way_W=forward.tolist(),
                residual=float(residual))


def _number(x):
    if type(x) not in (float, int) or not math.isfinite(x):
        raise ValueError("expected finite real number")
    return x


def _complex(x):
    if isinstance(x, list) and len(x) == 2:
        return complex(*map(_number, x))
    return complex(_number(x))


def _unit(v):
    if len(v) != 3 or not math.isclose(math.hypot(*map(_number, v)), 1, rel_tol=1e-12):
        raise ValueError("expected real unit vector")
    return np.array(v)


def solve(*, source, wavelength_nm, pitch_nm, cells, direction=(0, 0, 1),
          polarization=(1, 0, 0), rays=((0, 0, 1), (0, 0, -1)), nodes=24, rtol=.001, probes=None, receiver=None):
    """Solve a vacuum-host finite object. Double contour and angular sampling."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not isinstance(source, str) or not source.strip() or _number(wavelength_nm) <= 0
            or _number(pitch_nm) <= 0 or _number(rtol) <= 0 or type(nodes) is not int
            or not 8 <= nodes <= 48 or not 1 <= len(cells) <= 128 or not 1 <= len(rays) <= 512):
        raise ValueError("invalid source, dimensions, tolerance or sampling budget")
    detector = None
    if receiver is not None:
        if set(receiver) != {"cells", "normal", "irradiance_W_m2"}:
            raise ValueError("receiver requires cells, normal and irradiance_W_m2")
        recv = receiver["cells"]
        normal = _unit(receiver["normal"])
        irradiance = _number(receiver["irradiance_W_m2"])
        if (not recv or len(cells)+len(recv)>128 or np.count_nonzero(normal)!=1
                or irradiance <= 0):
            raise ValueError("use axis normal, positive intensity and at most 128 total cells")
        split = len(cells)
        cells = [*cells, *recv]
    t = 2*np.pi*pitch_nm/wavelength_nm
    if not .15 <= t <= 1:
        raise ValueError("require 0.15 <= vacuum wavenumber times pitch <= 1")
    d = _unit(direction)
    e = np.array([_complex(x) for x in polarization])
    norm = np.linalg.norm(e)
    if len(e) != 3 or not 0 < norm < np.inf or abs(d @ e) > 1e-12*norm:
        raise ValueError("require nonzero transverse polarization")
    e /= norm
    samples = np.array([_unit(ray) for ray in rays])
    edges, centers, contrast, incidence = {}, set(), [], []
    for cell in cells:
        if set(cell) != {"ijk", "n"}:
            raise ValueError("expected complete cubes with ijk and n")
        p = tuple(cell["ijk"])
        index = _complex(cell["n"])
        if (len(p) != 3 or any(type(i) is not int or abs(i)>10**6 for i in p)
                or p in centers or index.real <= 0 or index.imag < 0):
            raise ValueError("require distinct integer centers and passive dielectric")
        centers.add(p)
        contrast.append(index**2-1)
        incidence.append([edges.setdefault(key, len(edges)) for key in _edges(p)])
    xyz2 = np.array([key[0] for key in edges])
    axes = np.array([key[1] for key in edges])
    if len(edges) > 640 or np.ptp(xyz2, axis=0).max() > 20:
        raise ValueError("limit object to 640 edges and ten pitches per axis")
    if probes is not None:
        if (not 1 <= len(probes) <= 256 or any(
                len(p) != 3 or any(type(i) is not int or abs(i)>10**6 for i in p)
                or tuple(p) in centers for p in probes)):
            raise ValueError("require 1–256 empty integer probe cells")
    if receiver is not None:
        axis = int(np.argmax(abs(normal)))
        depth = [c["ijk"][axis] for c in recv]
        front = min(depth) if normal[axis]>0 else max(depth)
        pixels = [i+split for i, v in enumerate(depth) if v == front]
        detector = split, np.array(contrast), pixels, normal, irradiance
    chi = np.zeros(len(edges), complex)
    np.add.at(chi, incidence, np.array(contrast)[:, None]/4)
    q = 2*np.arcsin(t*d/2)
    incident = e[axes]*np.exp(.5j*(xyz2 @ q))
    args = (t, pitch_nm, xyz2, axes, chi, incident, np.array(incidence), np.imag(contrast))
    coarse, old = _run(*args, nodes, samples, detector)
    fine, field = _run(*args, 2*nodes, samples, detector)
    scale = fine["absorption_nm2"]+fine["scattering_nm2"]
    change = max(abs(fine[k]-coarse[k]) for k in ("extinction_nm2","scattering_nm2","absorption_nm2"))
    error = max(abs(fine["balance_nm2"]), change)
    score = max(float(np.max(abs(field-old))), fine["residual"], error/scale if scale else error)
    extra = {}
    if probes is not None:
        before, after = [
            _receive(t, pitch_nm, xyz2, axes, chi, values, n, probes, e, q)
            for n, values in ((nodes, old), (2*nodes, field))]
        delta = float(np.max(abs(before[1]-after[1])))
        score = max(score, delta)
        coarse["receiver"], fine["receiver"] = before[0], after[0]
        extra.update(probes=probes, receiver_change=delta)
    if receiver is not None:
        before, after = coarse["detection"], fine["detection"]
        unit = irradiance*(pitch_nm*1e-9)**2*len(pixels)
        def power(v):
            values = [v[k] for k in v if k.endswith("_W") and not k.startswith("cell_")]
            values.extend(x for k, x in v["blank_plane"].items() if k != "pixel_W")
            return np.concatenate((values, v["cell_received_W"], v["cell_one_way_W"],
                                   v["blank_plane"]["pixel_W"]))
        drift = float(np.max(abs(power(before)-power(after))))
        score = max(score, drift/unit, after["residual"])
        extra.update(receiver=receiver, pixel_ijk=[cells[i]["ijk"] for i in pixels],
                     power_change_W=drift, area_reference_W=unit)
        cells = cells[:split]
    result = dict(**extra, schema="os-photonics/open3d/1", source=source, wavelength_nm=wavelength_nm,
                  pitch_nm=pitch_nm, cells=cells, direction=direction, polarization=polarization,
                  rays=rays, rtol=rtol, phase_step_rad=q.tolist(), coarse=coarse, fine=fine,
                  max_change=score, grid_refinement_verified=False,
                  edge_xyz_nm=(xyz2*pitch_nm/2).tolist(), edge_axis=axes.tolist(),
                  edge_E=np.stack((field.real, field.imag), axis=-1).tolist(),
                  status="within_tolerance" if score <= rtol else "unresolved")
    json.dumps(result, allow_nan=False)
    return result


def detect(*, receiver, **model):
    """Solve the object and a passive receiver jointly with isolated controls."""
    if receiver is None:
        raise ValueError("provide a finite receiver")
    return solve(receiver=receiver, **model)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
