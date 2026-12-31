"""Finite cut of a conical RCWA stack on an open vector Yee lattice."""
import json
import math
import sys

from . import open3d
from .rcwa import _fourier, _index, _pairs, _real, np


def _layout(layers, period, periods, length, pitch, width):
    def grid(value, shift=False):
        count = _real(value, not shift)/pitch
        if (abs(count) > width or not shift and count < .5
                or not math.isclose(count, round(count), abs_tol=1e-10, rel_tol=0)):
            raise ValueError(f"require grid-aligned geometry within {width} pitches")
        return round(count)

    nx, ny = grid(period), grid(length)
    if not layers or type(periods) is not int or not 1 <= periods <= width//nx:
        raise ValueError("require layers and positive period count within grid budget")
    cells, labels, nz = [], [], 0
    for j, layer in enumerate(layers):
        _fourier(layer, period, np.array([0]))  # same segment and passivity checks
        depth = grid(layer["thickness_nm"])
        if nz+depth > width:
            raise ValueError("stack depth exceeds grid budget")
        shift = grid(layer.get("shift_nm", 0) % period, True)
        row = [k for k, (w, n) in enumerate(layer["segments"]) for _ in range(grid(w))]
        for x in range(nx*periods):
            k = row[(x-shift) % nx]
            for y in range(ny):
                for z in range(nz, nz+depth):
                    cells.append(dict(ijk=[x, y, z], n=layer["segments"][k][1]))
                    labels.append([x//nx, j, k])
        nz += depth
    # Cell centers in pitch units. Period floor(periods/2) is centered at x=0.
    origin = np.array([.5-(periods//2+.5)*nx, .5-.5*ny, .5])
    return cells, np.array(labels), origin


def _run(t, h, xyz2, axes, origin, edges, contrast, chi, incident, rays, nodes, controls):
    logs = {}
    linear = open3d._solver(t, xyz2, axes, nodes, *controls, logs)
    field, residual = linear(chi, incident, ["p", "s"])
    moment = chi[:, None]*field
    work = incident.conj().T @ moment
    extinction = t*h*h*(work-work.conj().T)/(2j)
    local = field[edges]
    loss = t*h*h*contrast.imag[:, None, None]*(local.conj().transpose(0, 2, 1) @ local)/4
    mu, w = np.polynomial.legendre.leggauss(nodes//2)
    phi = np.arange(nodes)*2*np.pi/nodes
    x = np.sqrt(1-mu[:, None]**2)*np.exp(1j*phi)
    shell = np.stack((x.real, x.imag, np.broadcast_to(mu[:, None], x.shape)), axis=-1)
    # Translation of the object multiplies both columns by the same outgoing
    # phase at each angle, and cancels only in the shell Gram integral.
    a = np.stack([open3d._shell_radiation(t, h, xyz2, axes, m, shell, complex_field=True)
                  for m in moment.T], axis=-1)
    scatter = (2*np.pi/nodes)*np.einsum("l,laui,lauj->ij", w, a.conj(), a)
    amplitude = np.stack([open3d._radiate(t, h, xyz2/2+origin, axes, m, rays, complex_field=True)
                          for m in moment.T], axis=-1)
    return dict(nodes=nodes, residual=residual, linear_solves=logs,
                extinction_nm2=extinction, scattering_nm2=scatter, absorption_nm2=loss.sum(axis=0),
                balance_nm2=extinction-scatter-loss.sum(axis=0),
                cell_absorption_nm2=loss, amplitude_nm=amplitude), field


def solve(*, source, wavelength_nm, period_nm, layers, periods, length_y_nm, pitch_nm,
          angle_deg=0, azimuth_deg=0, rays=((0, 0, 1), (0, 0, -1)),
          nodes=24, rtol=.001, backend="dense", linear_rtol=1e-10, max_iterations=256):
    """Return scattered Cartesian amplitudes and power matrices in incident p,s."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not isinstance(source, str) or not source.strip() or abs(_real(angle_deg, False)) >= 90
            or backend not in ("dense", "fft") or not 0 < _real(linear_rtol) < 1
            or type(max_iterations) is not int or not 1 <= max_iterations <= 4096
            or type(nodes) is not int or not 8 <= nodes <= 48 or not 1 <= len(rays) <= 512):
        raise ValueError("invalid source, incidence, solver or sampling budget")
    _real(rtol)
    t = 2*np.pi*_real(pitch_nm)/_real(wavelength_nm)
    if not .15 <= t <= 1:
        raise ValueError("require 0.15 <= vacuum wavenumber times pitch <= 1")
    width = 10
    if backend == "fft":
        from inspect import signature
        try:
            from scipy.sparse.linalg import gmres
        except ModuleNotFoundError:
            return dict(status="missing_dependency", package="scipy")
        if "rtol" not in signature(gmres).parameters:
            return dict(status="missing_dependency", package="scipy>=1.12")
        width = open3d.FFT_WIDTH
    cells, labels, origin = _layout(layers, _real(period_nm), periods, length_y_nm, pitch_nm, width)
    lookup = {}
    edges = np.array([[lookup.setdefault(e, len(lookup)) for e in open3d._edges(c["ijk"])]
                      for c in cells])
    if backend == "dense" and (len(cells) > 128 or len(lookup) > 640):
        raise ValueError("dense budget exceeded, use fft")
    xyz2, axes = map(np.array, zip(*lookup))
    contrast = np.array([_index(c["n"])**2-1 for c in cells])
    chi = np.zeros(len(lookup), complex)
    np.add.at(chi, edges, contrast[:, None]/4)
    theta, phi = math.radians(angle_deg), math.radians(_real(azimuth_deg, False))
    s = np.array([-math.sin(phi), math.cos(phi), 0])
    direction = np.array([s[1]*math.sin(theta), -s[0]*math.sin(theta), math.cos(theta)])
    basis = np.column_stack((np.cross(s, direction), s))
    q = 2*np.arcsin(t*direction/2)
    positions = xyz2/2+origin
    incident = basis[axes]*np.exp(1j*(positions @ q))[:, None]
    samples = np.array([open3d._unit(v) for v in rays])
    controls = backend, linear_rtol, max_iterations
    args = t, pitch_nm, xyz2, axes, origin, edges, contrast, chi, incident, samples
    low, old = _run(*args, nodes, controls)
    high, field = _run(*args, 2*nodes, controls)
    scale = np.linalg.norm(high["absorption_nm2"]+high["scattering_nm2"], 2) or 1
    changes = dict(edge_E=float(np.max(abs(old-field))), residual=high["residual"],
                   balance=float(np.linalg.norm(high["balance_nm2"], 2)/scale))
    for key in ("extinction_nm2", "scattering_nm2", "absorption_nm2", "cell_absorption_nm2",
                "amplitude_nm"):
        diff = np.linalg.norm(high[key]-low[key], 2, axis=(-2, -1))
        changes[key] = float(diff.max()/(math.sqrt(scale) if key == "amplitude_nm" else scale))
    for run in (low, high):
        loss = run["cell_absorption_nm2"]
        by_period = np.zeros((periods, 2, 2), complex)
        np.add.at(by_period, labels[:, 0], loss)
        run["period_absorption_nm2"] = by_period
        run["segment_absorption_nm2"] = []
        for j, layer in enumerate(layers):
            by_segment = np.zeros((len(layer["segments"]), 2, 2), complex)
            mask = labels[:, 1] == j
            np.add.at(by_segment, labels[mask, 2], loss[mask])
            run["segment_absorption_nm2"].append(_pairs(by_segment))
        for key, value in run.items():
            if isinstance(value, np.ndarray):
                run[key] = _pairs(value)
    ok = all(log["converged"] for run in (low, high) for log in run["linear_solves"].values())
    score = max(changes.values())
    result = dict(schema="os-photonics/rcwa-patch/1", source=source, wavelength_nm=wavelength_nm,
                  period_nm=period_nm, layers=layers, periods=periods, length_y_nm=length_y_nm,
                  pitch_nm=pitch_nm, angle_deg=angle_deg, azimuth_deg=azimuth_deg,
                  direction=direction.tolist(), basis_ps=basis.T.tolist(), rays=rays,
                  phase_step_rad=q.tolist(), origin_nm=(origin*pitch_nm).tolist(),
                  cells=cells, period_layer_segment=labels.tolist(), backend=backend,
                  linear_rtol=linear_rtol, max_iterations=max_iterations, rtol=rtol,
                  coarse=low, fine=high, edge_xyz_nm=(positions*pitch_nm).tolist(),
                  edge_axis=axes.tolist(), edge_E=_pairs(field), changes=changes,
                  max_change=score, grid_refinement_verified=False,
                  status="within_tolerance" if ok and score <= rtol else "unresolved")
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
