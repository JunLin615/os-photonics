"""Signed nonlinear residuals. Prospective #1110 comment 8225639630."""
import json
import numpy as np

from os_photonics import session
from os_photonics.vector_shell import solve
from angular_shell import M, reference, gradients, grid, compare
from graded_contrast import uniform
from graded_spatial import CAP, K, SHIFT
from shell_probe import geometries
from vector_shell import BASE, COARSE, FINE, N, R, ramp


def split(sample, voxel, target):
    ref, modes, _, _ = target
    y = np.vstack([ref, sample["values"], voxel["values"]])
    powers = np.vstack([modes, sample["mode_W"], voxel["mode_W"]])
    result = {}
    for name, delta, err in zip(("integration", "field"), np.diff(y, axis=0),
                                np.diff(powers, axis=0)):
        relative = abs(err[M != 1]).sum()/ref[3]
        ok = (np.all(abs(delta) <= CAP) and np.all(abs(delta[:3]) <= .05*abs(ref[:3]))
              and abs(err).sum() <= CAP[3] and relative <= .05)
        result[name] = dict(delta=delta.tolist(), mode_delta_W=err.tolist(),
                            mode_l1_W=abs(err).sum(), other_relative_l1=relative,
                            within_budget=bool(ok and sample["resolved"] and voxel["resolved"]))
    return result


def study(worker, sources, bg, degree, j, decompose=None):
    def profile(r):
        return ramp(r)**degree

    def index(p, d, harmonic):
        return N+d*profile(np.linalg.norm(p, axis=-1))*((p[..., 0]+1j*p[..., 1])**harmonic).real

    points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
    cuts = np.cumsum([len(g[-1]) for g in sources])[:-1]
    probes = {}

    def evaluate(d, harmonic, settings):
        row = solve(**BASE, **settings, irradiance_W_m2=1000, probes_nm=points,
                    shell_index=lambda p: index(p, d, harmonic))
        probes[d, settings["order"]] = np.split(row["electric"], cuts)
        return row

    targets = {(j, d): reference(d, j, evaluate) for d in (-.003, .003)}
    steps = (1e-4, 5e-5)
    for d in (0., *steps, *(-h for h in steps)):
        for settings in (COARSE, FINE):
            evaluate(d, j, settings)
    slopes = {i: gradients(i, profile, (j,)) for i in bg}
    for i, (axis, n, frame, _, _, _, p, vol) in enumerate(sources):
        def sampled(d, order):
            field = probes[d, order][i]
            eps = index(p@frame.T/R, d, j)**2
            heat = K*1e-15*((vol*eps.imag)@np.sum(abs(field)**2, axis=1))
            return field*(vol*(eps-1)/(4*np.pi))[:, None], heat

        def norm(e):
            return np.sqrt(vol@np.sum(abs(e)**2, axis=1))

        shift = max(norm(a[i]-probes[d, 10][i])/norm(probes[d, 10][i])
                    for (d, order), a in probes.items() if order == 8)
        fields = {} if decompose else None
        for args in grid(worker, n, axis, frame[0], j, index, fields):
            d, coords = args[:2]
            np.testing.assert_allclose(coords, p@frame.T, atol=1e-12)
            result = compare(j, *args, targets, bg, slopes)
            for order in (8, 10):
                full, heat = sampled(d, order)
                base, heat0 = sampled(0., order)
                delta = full-base
                parts = np.column_stack([delta, np.zeros_like(delta)]+[
                    delta-d*(sampled(h, order)[0]-sampled(-h, order)[0])/(2*h)
                    for h in steps])
                rows = compare(j, d, coords, full, parts, heat, heat-heat0,
                               targets, bg, slopes)["rows"]
                result["rows"]["sampled_"+str(order)] = rows["remainder"]
            rows = result["rows"]
            sample, low = rows["sampled_10"], rows["sampled_8"]
            diff = np.subtract(sample["values"], low["values"])
            modal = abs(np.subtract(sample["mode_W"], low["mode_W"])).sum()
            ok = shift <= 1e-5 and low["resolved"] and np.all(abs(diff) <= SHIFT) and modal <= SHIFT[3]
            sample.update(field_shift=shift, order_shift=diff.tolist(), order_l1_W=modal,
                          resolved=bool(sample["resolved"] and ok), joint=bool(sample["joint"] and ok))
            if decompose:
                sampled_fields = {k: e[i] for k, e in probes.items()}
                g = index(coords/R, 1., j)-N
                result["terms"] = decompose(fields, sampled_fields, vol, g, steps, args,
                                             targets, bg, slopes, j, rows, shift)
            yield dict(axis=axis, n=n, degree=degree, j=j, d=d, **result,
                       split=split(sample, rows["remainder"], targets[j, d]))


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometries(worker))
        for degree, j in ((1, 3), (2, 3), (2, 2)):
            for row in study(worker, sources, bg, degree, j):
                print(json.dumps(row, allow_nan=False), flush=True)
