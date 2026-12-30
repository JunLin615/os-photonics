"""First-order field correction of the mixed polarization. #1110 comment 8225857269."""
import json
import numpy as np
from os_photonics import session
from os_photonics.vector_shell import solve
from angular_shell import reference, gradients, grid, compare
from graded_contrast import uniform
from graded_spatial import SHIFT
from shell_probe import geometries
from vector_shell import BASE, COARSE, FINE, N, R, ramp


def study(worker, sources, bg, degree, j, custom=None, contrasts=(-.003, .003)):
    def profile(r):
        return ramp(r)**degree

    def index(p, d, harmonic):
        return N+d*profile(np.linalg.norm(p, axis=-1))*((p[..., 0]+1j*p[..., 1])**harmonic).real

    def shell(d, harmonic, settings, **kwargs):
        return solve(**BASE, **settings, irradiance_W_m2=1000,
                     shell_index=lambda p: index(p, d, harmonic), **kwargs)

    if custom is not None:
        index, slopes = custom
    else:
        slopes = {i: gradients(i, profile, (j,)) for i in bg}
    targets = {(j, d): reference(d, j, shell) for d in contrasts}
    points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
    cuts = np.cumsum([len(g[-1]) for g in sources])[:-1]
    steps = (1e-4, 5e-5)
    derivative = {}
    for settings in (COARSE, FINE):
        for h in steps:
            plus, minus = (shell(d, j, settings, expansion=1, probes_nm=points)["electric"]
                           for d in (h, -h))
            derivative[settings["order"], h] = np.split((plus-minus)/(2*h), cuts)

    for i, (axis, n, frame, _, _, _, p, vol) in enumerate(sources):
        fields = {}
        for args in grid(worker, n, axis, frame[0], j, index, fields, contrasts):
            d, coords, full, parts, heat, change = args
            np.testing.assert_allclose(coords, p@frame.T, atol=1e-12)
            result = compare(j, *args, targets, bg, slopes)
            g = index(coords/R, 1., j)-N
            scale = (vol*2*N*g*d**2/(4*np.pi))[:, None]
            rows = result["rows"]
            for order in (8, 10):
                update = np.column_stack([scale*(derivative[order, h][i]-
                                          (fields[h]-fields[-h])/(2*h)) for h in steps])
                trial = parts.copy()
                trial[:, 6:] += update
                row = compare(j, d, coords, full, trial, heat, change, targets, bg, slopes)
                rows["mixed_"+str(order)] = row["rows"]["remainder"]
            low, high = rows["mixed_8"], rows["mixed_10"]
            delta = np.subtract(high["values"], low["values"])
            modal = abs(np.subtract(high["mode_W"], low["mode_W"])).sum()
            ok = low["resolved"] and np.all(abs(delta) <= SHIFT) and modal <= SHIFT[3]
            high.update(order_shift=delta.tolist(), order_l1_W=modal,
                        resolved=bool(high["resolved"] and ok), joint=bool(high["joint"] and ok))
            yield dict(axis=axis, n=n, degree=degree, j=j, d=d, **result)


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometries(worker))
        for degree, j in ((1, 3), (2, 3), (2, 2), (1, 1)):
            for row in study(worker, sources, bg, degree, j):
                print(json.dumps(row, allow_nan=False), flush=True)
