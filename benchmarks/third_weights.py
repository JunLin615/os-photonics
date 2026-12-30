"""Synthetic orbit cubature. #1110 comment 8227025856."""
import json
import numpy as np
from os_photonics import session
from os_photonics.shell_weights import adjust
from third_mode import (grids, reverse, continuum, voxel, norm, measure, contract,
                        STEPS, COARSE, FINE, R)


def experiment(worker, sources, points, receivers, sign):
    solutions = [continuum(sign, points, *args) for args in
                 [(COARSE, (8, 10, 17), 10), (FINE, (10, 12, 21), 12)]]
    i = 0
    for setup in sources:
        axis, n, *_, p, vol = setup
        sl = slice(i, i+len(vol))
        i += len(vol)
        g = solutions[-1][2][sl]
        fields, baseline = voxel(worker, setup, g, 1+3*sign)
        rules = {"original": vol}
        info = {}
        for power in (1, 3):
            for degrees in ((6,), (6, 8)):
                key = f"p{power}_d{degrees[-1]}"
                fit = adjust(points_nm=p, volumes_nm3=vol, radius_nm=R, degrees=degrees,
                             power=power, cap=3.)
                rules[key] = fit["weights_nm3"]
                info[key] = dict(residual=fit["relative_residual"], orbits=fit["orbits"],
                                 limits=[float(f(fit["factors"])) for f in (min, max)])
        estimates = []
        for receiver, (_, _, _, first, second) in zip(receivers, solutions):
            readout = receiver[int(sign > 0), :, :, sl]
            estimates.append({key+"_"+label: contract(readout, w, g, a, b)
                              for key, w in rules.items()
                              for label, (a, b) in (("voxel", fields), ("shell", (first[sl], second[sl])))})
        for d in STEPS:
            low, ref = [s[0][d] for s in solutions]
            shift = norm(low-ref)/norm(ref)
            rows = {key: measure(f, ref, shift) for key, f in baseline[d].items()}
            for key, f in estimates[1].items():
                diff = norm(f-estimates[0][key])*d**3/norm(ref)
                rows[key] = measure(f*d**3, ref, max(shift, diff))
            yield dict(axis=axis, n=n, sign=sign, d=d, rules=info, rows=rows)


if __name__ == "__main__":
    with session() as worker:
        sources = list(grids(worker))
        points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
        receivers = [reverse(points, 10, 17), reverse(points, 12, 21)]
        for sign in (-1, 1):
            for row in experiment(worker, sources, points, receivers, sign):
                print(json.dumps(row, allow_nan=False), flush=True)
