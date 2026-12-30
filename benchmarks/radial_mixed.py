"""Cross-profile and orientation check. #1110 comment 8225971668."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.graded_interior import electric
from graded_projection import JONES
from graded_spatial import prepare, SHIFT, R
from graded_spin import index
from graded_tangent import background, trial

N = 1.5+.01j
STEPS = (1e-4, 5e-5)


def setup(run, n, axis, x):
    frame, _, _, sphere, solve, sites, points, _, _, vol = prepare(run, n, 0, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    p = points@frame.T
    g = np.maximum(0, 2*np.linalg.norm(p, axis=1)/R-1)-17/32

    @lru_cache(None)
    def source(d):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=index(r, d)) for s, r in zip(sites, points)]
        out = solve()
        moments = out["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])

        def extract(key):
            return (np.array([s[key] for s in moments])@np.array([1, 1j]))@frame.T

        return extract("moment_nm3"), extract("material_field"), out["absorption_nm2"]*1e-15

    def sample(h, order):
        return electric(points_nm=p, radius_nm=R, wavelength_nm=532, jones=JONES, counter=1j,
                        core=N-17*h/32, edge=N+15*h/32, order=order)

    base, _, heat0 = source(0)
    slopes, changes = [], {10: [], 12: []}
    for h in STEPS:
        plus, minus = source(h), source(-h)
        slopes.append((plus[0]-minus[0])/(2*h))
        for order in changes:
            update = (sample(h, order)-sample(-h, order)-(plus[1]-minus[1]))/(2*h)
            changes[order].append((vol*2*N*g/(4*np.pi))[:, None]*update)

    def evaluate(d, bg, vector):
        full, _, heat = source(d)
        delta = full-base
        parts = np.column_stack([np.zeros_like(full)]+[delta-d*s for s in slopes])
        result = trial(p, parts, bg, d, vector)
        rows = result["rows"]
        for order in changes:
            corrected = parts.copy()
            corrected[:, 3:] += d*d*np.column_stack(changes[order])
            rows[str(order)] = trial(p, corrected, bg, d, vector)["rows"]["remainder"]
        a, b = rows["10"], rows["12"]
        diff = np.subtract(b["values"], a["values"])
        modal = abs(np.subtract(b["mode_W"], a["mode_W"])).sum()
        ok = np.all(abs(diff) <= SHIFT) and modal <= SHIFT[3] and a["resolved"]
        b.update(order_shift=diff.tolist(), order_l1_W=modal, joint=bool(b["joint"] and ok),
                 resolved=bool(b["resolved"] and ok))
        for name, field, matched in (("raw", full, False), ("matched", delta, True)):
            controls = {key: ((lambda _: None), 0.) for key in bg}
            if matched:
                controls = {key: (lambda d, f=f: f(0), 0.) for key, (f, _) in bg.items()}
            row = trial(p, np.tile(field, (1, 3)), controls, d, vector)["rows"]["linear"]
            row["heat_W"] = heat if not matched else heat-heat0+bg[20][0](0)["absorption_nm2"]*1e-15
            rows[name] = row
        return dict(axis=axis, n=n, d=d, **result)

    return evaluate


if __name__ == "__main__":
    with session() as worker:
        bg = {i: background(worker, i) for i in (12, 20)}
        for axis, x, contrasts in [([0, 0, 1], [1, 0, 0], (-.001, .001)),
                                    ([1, 2, 5], [2, -1, 0], (-.001, .001, -.003, .003)),
                                    ([2, 3, 5], [3, -2, 0], (-.002, .002))]:
            for n in (6, 7, 8):
                evaluate = setup(worker, n, axis, x)
                for d in contrasts:
                    for vector in ([.5, 0], [.6, .8]):
                        print(json.dumps(evaluate(d, bg, vector), allow_nan=False), flush=True)
