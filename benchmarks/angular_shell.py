"""Absolute angular material transfer. Protocol #1110 comment 8224809570."""
import json
import numpy as np
from os_photonics import session
from os_photonics.graded_sidebands import derivative
from graded_contrast import uniform
from graded_spatial import prepare, score, KEYS, SHIFT, CAP
from graded_spectrum import radiation
from vector_shell import BASE, N, R, COARSE, FINE, values, run, material, ramp

M = np.arange(-20, 21)


def reference(d, j, evaluate=run):
    a, b = evaluate(d, j, COARSE), evaluate(d, j, FINE)
    delta = np.r_[abs(values(a)-values(b)),
                  np.linalg.norm(np.pad(a["power_W"], 2)-b["power_W"], 1)]
    balance = max(abs(row["heat_W"]-row["net_W"]) for row in (a, b))
    if not (np.all(delta <= SHIFT) and balance <= SHIFT[2]):
        raise ArithmeticError("unresolved vector reference")
    modes = np.pad(b["power_W"], 10)
    return np.r_[values(b), modes[M != 1].sum()], modes, delta, balance


def gradients(count, profile=ramp, harmonics=(1, 3)):
    def get(radial, polar, azimuth):
        return derivative(**BASE, edge=N, harmonics=harmonics, radial=radial, polar=polar,
                          azimuth=azimuth, outgoing=count, radial_profile=profile)

    m, _, _, slope = get(10, 12, 21)
    error = np.max(abs(slope-get(8, 10, 17)[3]))*2*np.pi/532
    if not error <= 1e-7:
        raise ArithmeticError("unresolved reciprocal slopes")
    a = 2*np.pi*np.arange(2*count+1)/(2*count+1)
    return {j: np.einsum("amp,tm->atp", slope[:, abs(m-1) == j],
                         np.exp(1j*np.outer(a, m[abs(m-1) == j]))) for j in harmonics}


def grid(worker, n, axis, x, j, index=material, fields=None, contrasts=(-.003, .003)):
    frame, _, _, sphere, solve, sites, points, _, _, _ = prepare(worker, n, 0, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    p = points@frame.T

    def source(d):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[z.real, z.imag])
                                  for s, z in zip(sites, index(p/R, d, j))]
        out = solve()
        moments = out["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])
        if fields is not None:
            e = np.array([s["material_field"] for s in moments])@np.array([1, 1j])
            fields[d] = e@frame.T
        a = (np.array([s["moment_nm3"] for s in moments])@np.array([1, 1j]))@frame.T
        return a, out["absorption_nm2"]*1e-15

    base, heat0 = source(0)
    slopes = [(source(h)[0]-source(-h)[0])/(2*h) for h in (1e-4, 5e-5)]
    for d in contrasts:
        full, heat = source(d)
        delta = full-base
        parts = np.column_stack([delta, np.zeros_like(delta)]+[delta-d*s for s in slopes])
        yield d, p, full, parts, heat, heat-heat0


def compare(j, d, p, full, parts, heat, change, targets, bg, slopes):
    ref, target, shift, gap = targets[j, d]

    def flux(count):
        def transform(v):
            return lambda k: (np.exp(-1j*k@p.T)@v, None)

        y0, power0, _ = radiation(transform(full), count)
        # A nonzero input harmonic has zero first-order co-polar extinction.
        added = d*slopes[count][j][:, :, None, :]*np.array([0, 1, 1, 1])[:, None]
        y, power, _ = radiation(transform(parts), count, bg[count], added=added)
        return np.vstack([y0, y]), np.pad(np.vstack([power0, power]),
                                         ((0, 0), (20-count, 20-count)))

    y, power = flux(20)
    coarse, low = flux(12)
    rows = {}
    local = [heat, change+bg[20]["absorption_nm2"]*1e-15, None, None]
    for i, key in enumerate(("voxel", "matched", "linear", "remainder")):
        row = rows[key] = score(y[i], y[i]-coarse[i], power[i].tolist(), local[i], ref)
        error = abs(power[i]-target)
        rel = error[M != 1].sum()/ref[3]
        angular = abs(low[i]-power[i]).sum()
        ok = angular <= SHIFT[3]
        if i == 3:
            step = abs(power[4]-power[3]).sum()
            dy = y[4]-y[3]
            row.update(step_l1_W=step, step=dy.tolist())
            ok = ok and step <= SHIFT[3] and np.all(abs(dy) <= SHIFT)
        row["resolved"] = bool(row["resolved"] and ok)
        row["joint"] = bool(row["resolved"] and row["joint"] and error.sum() <= CAP[3]
                            and rel <= .05)
        row.update(mode_l1_W=error.sum(), other_relative_l1=rel, mode_shift_W=angular)
    return dict(keys=KEYS, ref=ref.tolist(), ref_modes_W=target.tolist(),
                reference_shift=shift.tolist(), heat_gap_W=gap, rows=rows)


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        slopes = {i: gradients(i) for i in bg}
        targets = {(j, d): reference(d, j) for j in (1, 3) for d in (-.003, .003)}
        for j in (1, 3):
            for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 2, 5], [2, -1, 0])]:
                for n in (6, 7, 8):
                    for args in grid(worker, n, axis, x, j):
                        result = compare(j, *args, targets, bg, slopes)
                        print(json.dumps(dict(axis=axis, n=n, j=j, d=args[0], **result),
                                         allow_nan=False), flush=True)
