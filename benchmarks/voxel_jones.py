"""Synthetic voxel transfer under opposed polarizations. #1110 comment 8232898720."""
from itertools import product
import json
import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import jones_flux
from os_photonics.vacuum_stress import integrate
from os_photonics.green_jones import phase_bounds
from os_photonics.vector_shell import solve

SHIFT = np.array([1e-28, 1e-33, 1e-18, 1e-20])
CAP = np.array([3e-22, 1e-32, 3e-17, 1e-17])
R, N = 142.08, 1.5+.01j
LIGHT = dict(wavelength_nm=532, irradiance_W_m2=1000)
PHASE = np.arange(4)*np.pi/2
AXES = [([0, 0, 1], [1, 0, 0]), ([1, 2, 5], [2, -1, 0])]
CASES = [(0, 0), (1, 0), (2, 37), (3, -21)]


def profile(p, j, angle):
    radius = np.linalg.norm(p, axis=-1)
    scale = .003*np.exp(-1j*j*np.deg2rad(angle)) if j else 0
    if j < 0:
        return N+scale*np.maximum(0, 2*radius-1)*(p[..., 0]-1j*p[..., 1])**abs(j)
    return N+scale*np.maximum(0, 2*radius-1)*(p[..., 0]+1j*p[..., 1])**j


def continuum(j, angle, *, spectra=None, phases=PHASE):
    values, gap = [], []
    for i, order in enumerate((13, 15) if abs(j) >= 3 else (10, 12)):
        values.append([])
        for phi in phases:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
            a = solve(**LIGHT, order=order, polar=22+4*i, azimuth=45+8*i, radial=14+2*i,
                      shell_index=lambda p: profile(p, j, angle), radius_nm=R, core=N,
                      waves=waves)
            if spectra is not None:
                spectra.append((a["m"], a["power_W"]))
            gap.append(abs(a["heat_W"]-a["net_W"]))
            values[-1].append([a["axial_N"], a["torque_Nm"], a["net_W"],
                               a["power_W"][abs(a["m"]) != 1].sum()])
    return np.array(values), max(gap)


def voxel(run, n, axis, transverse, j, angle, *, quarter_turn=False, fields=None,
          radius=R, wavelength=532, material=None, fields_only=False):
    z = np.asarray(axis)/np.linalg.norm(axis)
    x = np.asarray(transverse)/np.linalg.norm(transverse)
    y = np.cross(z, x)
    sphere = dict(radius_nm=radius, diameter_cells=n, match_sixth=True, n=[1.5, .01],
                  linear_correction=True, radial_correction=True, harmonic_correction=True,
                  cubic_correction=True)

    def moments(direction, pol):
        a = run(dict(task="voxeliter", wavelength_nm=wavelength, direction=direction.tolist(),
                     polarization=np.column_stack([pol, np.zeros(3)]).tolist(), sphere=sphere,
                     force_irradiance_W_m2=1000, max_cells=512, pair_cache_bytes=1048576))["result"]
        if a["status"] != "converged":
            raise ArithmeticError(a["status"])
        return a["moments"]

    sites = moments(z, x)
    points = np.array([s["center_nm"] for s in sites])
    local = points@np.stack([x, y, z]).T/radius
    index = profile(local, j, angle) if material is None else material(local)
    sphere["site_indices"] = [dict(ijk=s["ijk"], n=[a.real, a.imag])
                              for s, a in zip(sites, index)]

    interior = []

    def field(direction, pol):
        data = moments(direction, pol)
        np.testing.assert_array_equal(points, [s["center_nm"] for s in data])
        if fields is not None:
            interior.append(np.asarray([s["material_field"] for s in data])@[1, 1j])
        return np.asarray([s["moment_nm3"] for s in data])@[1, 1j]

    if quarter_turn:
        x, y = y, -x
    plus, minus = field(z, x), field(-z, y)

    if fields is not None:
        fields.update(points=points, plus=plus, minus=minus, direction=z,
                      interior=np.array(interior), index=index, ijk=[s["ijk"] for s in sites],
                      volume=np.array([s["material_volume_nm3"] for s in sites]))

    if fields_only:
        return

    def read(phi, count, check=False):
        q = np.exp(1j*phi)
        p = plus+q*minus
        moments = [dict(center_nm=r, moment_nm3=np.column_stack([v.real, v.imag]))
                   for r, v in zip(points, p)]
        args = dict(LIGHT, wavelength_nm=wavelength, moments=moments, direction=z)
        out = jones_flux(**args, transverse=x, forward=[1, 0], reverse=[0, q],
                         nodes=count, cutoff=count)
        result = np.array([out[key] for key in ("axial_N", "torque_Nm", "net_W", "other_W")])
        if check:
            a = integrate(**args, source="synthetic", object_nm=radius, surface_nm=2.2*radius, nodes=40,
                          polarization=x, counter=[q.real, q.imag], counter_jones=[[0, 0], [1, 0]])
            return abs(result[:3]-[a["longitudinal_N"], z@a["torque_Nm"], a["absorption_nm2"]*1e-15])
        return result

    stress = read(.37, 20, True).tolist() if (n, j) == (6, 1) else None
    return np.array([[read(phi, count) for phi in PHASE] for count in (12, 20)]), stress


def score(previous, n, axis, x, j, angle, center, width, name, data, target, gap, base_gap, stress):
    low, ref, coarse, pred = [phase_bounds(row, center, width)
                              for row in (*target, *data)]
    shift = np.maximum(abs(low-ref), abs(coarse-pred)).max(axis=0)
    resolved = (shift <= SHIFT) & (max(gap, base_gap) <= SHIFT[2])
    if stress is not None:
        resolved[:3] &= stress <= SHIFT[:3]
    error = pred-ref
    passed = resolved & np.all((abs(error) <= CAP) &
                               (abs(error) <= .05*abs(ref)), axis=0)
    key = j, center, width, name
    change = (abs(pred-previous[key]).max(axis=0).tolist()
              if key in previous else None)
    previous[key] = pred

    def direction(v):
        return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

    return dict(n=n, axis=axis, transverse=x, j=j, angle_deg=angle, method=name,
               center_rad=center, half_width_rad=width, stress_error=stress,
               keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], grid_change=change,
               ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
               shift=shift.tolist(), ref_sign=direction(ref).tolist(),
               pred_sign=np.where(resolved, direction(pred), 0).tolist(),
               resolved=resolved.tolist(), passed=passed.tolist())


def trial(run, refs, axis, x):
    previous = {}
    for n in (6, 7, 8):
        base, _ = voxel(run, n, axis, x, 0, 0)
        for j, angle in CASES[1:]:
            direct, stress = voxel(run, n, axis, x, j, angle)
            target, gap = refs[j]
            for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                for name, data in (("direct", direct), ("matched", direct-base+refs[0][0])):
                    yield score(previous, n, axis, x, j, angle, center, width, name,
                                data, target, gap, refs[0][1], stress)


if __name__ == "__main__":
    references = {j: continuum(j, angle) for j, angle in CASES}
    with session() as worker:
        for pair in AXES:
            for record in trial(worker, references, *pair):
                print(json.dumps(record, allow_nan=False), flush=True)
