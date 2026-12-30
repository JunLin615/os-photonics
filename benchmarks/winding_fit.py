"""Signed outer shell fits. #1110 comment 8228524198. Read third_mode JSON lines."""
import json
import sys
import numpy as np
from os_photonics import session
from os_photonics.winding_fit import reconstruct
from os_photonics.shell_meridian import grid, receiver, readout
from os_photonics.shell_profile import perturbation
from third_mode import grids, MU, R, N, COARSE, FINE, STEPS, continuum, voxel, measure, norm


def rule(radial, polar, azimuth, order):
    q, w = grid(R, radial, polar)
    return q, receiver(points_nm=q, weights_nm3=w, radius_nm=R, wavelength_nm=532, core=N,
                       cosines=MU, azimuth=azimuth, order=order)


def experiment(worker, controls):
    sources = list(grids(worker))
    points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
    rules = [rule(8, 10, 19, 10), rule(10, 12, 23, 12)]
    for sign in (-1, 1):
        solutions = [continuum(sign, points, *args) for args in
                     [(COARSE, (8, 10, 17), 10), (FINE, (10, 12, 21), 12)]]
        offset = 0
        for setup in sources:
            axis, n, *_, vol = setup
            sl = slice(offset, offset+len(vol))
            offset += len(vol)
            fields, _ = voxel(worker, setup, solutions[-1][2][sl], 1+3*sign)
            for degree in (2, 3, 4):
                for kind in ("sampled", "voxel"):
                    key = dict(axis=axis, n=n, sign=sign, degree=degree, kind=kind)
                    estimates, condition = [], []
                    for (q, h), sol in zip(rules, solutions):
                        g = perturbation(q/R, [(1, 17, 1), (1, 107, sign*1j)])
                        values = [np.zeros_like(q)]
                        inputs = fields if kind == "voxel" else [v[sl] for v in sol[3:]]
                        try:
                            for i, f in enumerate(inputs, 1):
                                fit = reconstruct(points_nm=points[sl], volume_nm3=vol, field=f,
                                                  targets_nm=q, radius_nm=R, mode=1+i*sign, degree=degree)
                                values.append(fit["field"])
                                condition.extend(fit["condition"])
                        except ArithmeticError:
                            break
                        _, out = readout(kernel=h, core=N, spin=1, winding=sign, delta_index=g,
                                         electric_terms=values)
                        estimates.append(out[-1])
                    for d in STEPS:
                        control = controls[tuple(axis), n, sign, d]
                        if len(estimates) != 2:
                            yield dict(**key, d=d, controls=control, status="unresolved")
                            continue
                        low, ref = [s[0][d] for s in solutions]
                        shift = max(norm(low-ref), norm(estimates[0]-estimates[1])*d**3)/norm(ref)
                        yield dict(**key, d=d, controls=control, status="computed", condition=max(condition),
                                   **measure(estimates[-1]*d**3, ref, shift))


if __name__ == "__main__":
    controls = {(tuple(r["axis"]), r["n"], r["sign"], r["d"]):
                {k: v["error"] for k, v in r["rows"].items()} for r in map(json.loads, sys.stdin)}
    with session() as worker:
        for row in experiment(worker, controls):
            print(json.dumps(row, allow_nan=False), flush=True)
