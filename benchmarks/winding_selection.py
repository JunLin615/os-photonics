"""Conditional winding projections, #1110 comment 8233077141."""
import json
from itertools import product

import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import winding_increment
from voxel_jones import AXES, LIGHT, PHASE, SHIFT, continuum, voxel, score

STUDY = [(3, -21), (4, 13)]


def reference(study=STUDY):
    uniform = []
    refs = {0: continuum(0, 0, spectra=uniform)}
    gaps = {}
    for j, angle in study:
        spectrum = []
        refs[j] = continuum(j, angle, spectra=spectrum)
        changes, omitted = [], []
        for (m, a), (b, p) in zip(spectrum, uniform):
            changes.append(abs(a[abs(m) == 1]-p[abs(b) == 1]).sum())
            forbidden = ~np.isin(m, [s+j*k for s in (-1, 1) for k in range(7)])
            omitted.append(a[forbidden].sum())
        gaps[j] = [max(changes), max(omitted)]
    return refs, gaps


def project(data, bg, j, first):
    points = data["points"]
    np.testing.assert_array_equal(points, bg["points"])
    plus = data["plus"]-bg["plus"]
    minus = data["minus"]-bg["minus"]
    ignored = []

    def read(phi, count):
        p = plus+np.exp(1j*phi)*minus
        moments = [dict(center_nm=r, moment_nm3=np.column_stack([v.real, v.imag]))
                   for r, v in zip(points, p)]
        row = winding_increment(**LIGHT, difference_moments=moments, direction=data["direction"],
                                winding=j, first_only=first, nodes=count, cutoff=count)
        ignored.append(row["omitted_W"])
        return [row[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")]

    return np.array([[read(phi, c) for phi in PHASE] for c in (12, 20)]), max(ignored)


def trial(run, refs, gaps, axis, x):
    previous = {}
    for n in (6, 7, 8):
        bg = {}
        base, _ = voxel(run, n, axis, x, 0, 0, fields=bg)
        for j, angle in STUDY:
            if j == 4 and n == 8:
                continue
            target, gap = refs[j]
            data = {}
            direct, _ = voxel(run, n, axis, x, j, angle, fields=data)
            methods = dict(direct=direct, matched=direct-base+refs[0][0])
            omitted = {}
            for name in ("first", "allowed"):
                delta, omitted[name] = project(data, bg, j, name == "first")
                methods[name] = refs[0][0]+delta
            for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                for name, values in methods.items():
                    row = score(previous, n, axis, x, j, angle, center, width, name,
                                values, target, gap, refs[0][1], None)
                    ok = max(gaps[j]) <= SHIFT[3]
                    if name in omitted and not ok:
                        row.update(resolved=[False]*4, passed=[False]*4, pred_sign=[0]*4)
                    yield dict(**row, reference_m1_change_W=gaps[j][0],
                               reference_forbidden_W=gaps[j][1],
                               discarded_sample_peak_W=omitted.get(name))


if __name__ == "__main__":
    refs, gaps = reference()
    with session() as worker:
        for pair in AXES:
            for row in trial(worker, refs, gaps, *pair):
                print(json.dumps(row, allow_nan=False), flush=True)
