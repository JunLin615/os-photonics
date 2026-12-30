"""Separate constitutive terms in the polarization remainder. #1110 comment 8225819163."""
import json
import numpy as np
from os_photonics import session
from angular_shell import compare
from shell_remainder import split, study
from shell_probe import geometries
from graded_contrast import uniform
from graded_spatial import SHIFT
from vector_shell import N


def components(field, d, g, vol, steps):
    def terms(t):
        change = field(t)-field(0.)
        dn = t*g[:, None]
        return np.stack([(N*N-1)*change, dn*(2*N+dn)*change,
                         dn**2*field(0.)])*vol[None, :, None]/(4*np.pi)

    return np.concatenate([terms(d)-d*(terms(h)-terms(-h))/(2*h)
                           for h in steps], axis=2)


def decompose(fields, sampled, vol, g, steps, args, targets, bg, slopes, j, rows, shift):
    d, coords, full, parts, heat, change = args
    voxel = components(fields.get, d, g, vol, steps)
    np.testing.assert_allclose(voxel.sum(axis=0), parts[:, 6:], atol=2e-8, rtol=1e-7)
    stages = {}
    for order in (8, 10):
        continuous = components(lambda t: sampled[t, order], d, g, vol, steps)
        for name, indices in (("field", [0]), ("both", [0, 1]),
                              ("all", [0, 1, 2]), ("mixed_only", [1])):
            selected = voxel.copy()
            selected[indices] = continuous[indices]
            trial = np.column_stack([parts[:, :6], selected.sum(axis=0)])
            row = compare(j, d, coords, full, trial, heat, change, targets, bg, slopes)["rows"]["remainder"]
            if order == 10:
                low = stages[name]
                delta = np.subtract(row["values"], low["values"])
                modal = abs(np.subtract(row["mode_W"], low["mode_W"])).sum()
                ok = (shift <= 1e-5 and low["resolved"] and np.all(abs(delta) <= SHIFT)
                      and modal <= SHIFT[3])
                row.update(order_shift=delta.tolist(), order_l1_W=modal,
                           resolved=bool(row["resolved"] and ok), joint=bool(row["joint"] and ok))
            stages[name] = row
    np.testing.assert_allclose(stages["all"]["mode_W"], rows["sampled_10"]["mode_W"],
                               atol=1e-22, rtol=0)
    for name, start in (("field", "remainder"), ("both", "field"), ("all", "both"),
                        ("mixed_only", "remainder")):
        previous = rows["remainder"] if start == "remainder" else stages[start]
        stages[name]["increment"] = split(previous, stages[name], targets[j, d])["field"]
    return stages


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometries(worker))
        for degree, j in ((1, 3), (2, 3), (2, 2)):
            for row in study(worker, sources, bg, degree, j, decompose):
                print(json.dumps(row, allow_nan=False), flush=True)
