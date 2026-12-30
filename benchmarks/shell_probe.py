"""Sitewise angular shell comparison, #1110 comment 8225165162."""
import json
from itertools import product

import numpy as np
from os_photonics import session
from os_photonics.vector_shell import solve
from angular_shell import reference, M
from graded_spatial import prepare, score, SHIFT, CAP, KEYS, K
from graded_spectrum import radiation
from graded_contrast import uniform
from vector_shell import BASE, COARSE, FINE, R, N, material


def geometries(worker):
    for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 2, 5], [2, -1, 0])]:
        for n in (6, 7, 8):
            frame, _, _, sphere, run, sites, points, _, _, vol = prepare(worker, n, 0, axis, x)
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
            yield axis, n, frame, sphere, run, sites, points, vol


def probe(sources, d, j, grid):
    p = np.vstack([points@frame.T for _, _, frame, _, _, _, points, _ in sources])
    out = solve(**BASE, **grid, irradiance_W_m2=1000, probes_nm=p,
                shell_index=lambda q: material(q, d, j))
    return np.split(out["electric"], np.cumsum([len(s[-1]) for s in sources])[:-1])


def compare(geometry, bg, d, j, target, low, exact, uniform_field):
    axis, n, frame, sphere, run, sites, points, vol = geometry
    p = points@frame.T
    ref, modes, shift, gap = target
    indices = material(p/R, d, j)

    def voxel(values):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[v.real, v.imag])
                                  for s, v in zip(sites, values)]
        moments = run()["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])
        np.testing.assert_array_equal(vol, [s["material_volume_nm3"] for s in moments])
        return (np.array([s["material_field"] for s in moments])@np.array([1, 1j]))@frame.T

    solved = voxel(indices)
    baseline = voxel(np.full_like(indices, N))

    def norm(e):
        return np.sqrt(vol@np.sum(abs(e)**2, axis=1))

    sensitivity = norm(low-exact)/norm(exact)
    field_error = norm(solved-exact)/norm(exact)

    def polarization(a, b, eps):
        density = np.stack([K*eps.imag*np.sum(abs(e)**2, axis=1) for e in (a, b)])
        moments = np.column_stack([a, b])*(vol*(eps-1)/(4*np.pi))[:, None]
        return moments, density

    total, loss = polarization(exact, solved, indices**2)
    base, loss0 = polarization(uniform_field, baseline, np.full_like(indices, N*N))
    relative = (vol@abs(loss[1]-loss[0]))/(vol@loss[0])
    rows = {}
    for matched in (False, True):
        def flux(count):
            def transform(k):
                return np.exp(-1j*k@p.T)@(total-base if matched else total), None

            y, power, _ = radiation(transform, count, bg[count] if matched else None)
            return y, np.pad(power, ((0, 0), (20-count, 20-count)))

        heat = loss@vol*1e-15
        if matched:
            heat += (bg[20]["absorption_nm2"]-loss0@vol)*1e-15
        a, b = flux(12)
        y, power = flux(20)
        block = rows["matched" if matched else "absolute"] = {}
        for i, key in enumerate(("sampled", "voxel")):
            row = block[key] = score(y[i], y[i]-a[i], power[i].tolist(), heat[i], ref)
            error = abs(power[i]-modes)
            rel = error[M != 1].sum()/ref[3]
            angular = abs(power[i]-b[i]).sum()
            row["resolved"] = bool(row["resolved"] and angular <= SHIFT[3] and sensitivity <= 1e-5)
            row["joint"] = bool(row["resolved"] and row["joint"] and error.sum() <= CAP[3]
                                and rel <= .05)
            row.update(mode_l1_W=error.sum(), other_relative_l1=rel, mode_shift_W=angular,
                       increment=(y[i]-(ref if i == 0 else y[0])).tolist())
    return dict(axis=axis, n=n, j=j, d=d, ref=ref.tolist(), keys=KEYS,
                reference_shift=shift.tolist(), heat_gap_W=gap, field_shift=sensitivity,
                field_relative=field_error, loss_relative=relative,
                field_pass=bool(sensitivity <= 1e-5 and field_error <= .005),
                loss_pass=bool(sensitivity <= 1e-5 and relative <= .005), rows=rows)


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometries(worker))
        base = probe(sources, 0, 0, FINE)
        for j, d in product((1, 3), (-.003, .003)):
            target = reference(d, j)
            low = probe(sources, d, j, COARSE)
            fine = probe(sources, d, j, FINE)
            for g, a, b, c in zip(sources, low, fine, base):
                print(json.dumps(compare(g, bg, d, j, target, a, b, c), allow_nan=False), flush=True)
