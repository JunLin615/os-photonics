"""Independent first variation and a nonlinear remainder. #1110 comment 8224641279."""
from copy import deepcopy
import json

import numpy as np
from os_photonics import session
from os_photonics.graded_sensitivity import radial_slopes
from graded_spatial import prepare, score, continuum, KEYS, R, K, SHIFT, CAP
from graded_spectrum import radiation
from graded_contrast import uniform
from graded_offset import reference_modes, M
from graded_spin import index


def background(run, count):
    bg = uniform(run, count)
    mu = np.r_[1., -1., np.polynomial.legendre.leggauss(count)[0]]

    def slopes(a, b, c):
        return radial_slopes(radius_nm=R, wavelength_nm=532, host=1.5+.01j, counter=1j,
                             cosines=mu, radial=a, polar=b, azimuth=c,
                             index_profile=lambda r: np.maximum(0, 2*r-1)-17/32)

    fine = slopes(10, 12, 21)
    sensitivity = np.max(abs(fine-slopes(8, 10, 17)))
    if not sensitivity <= 1e-7:
        raise ArithmeticError(f"unresolved continuum slopes {sensitivity}")

    def expand(d):
        result = deepcopy(bg)
        ext = 4*np.pi/K**2*(fine[:2, 0]*[1, -1j]).real
        result["extinction_by_wave_nm2"] = np.array(bg["extinction_by_wave_nm2"])+d*ext
        for v, delta in zip(result["angular"], fine[2:]):
            for key, a in zip(("S1", "S2"), delta):
                z = complex(*v[key])+d*a
                v[key] = [z.real, z.imag]
        return result

    return expand, sensitivity


def solve_grid(run, n, axis, x):
    frame, _, _, sphere, solve, sites, points, _, _, _ = prepare(run, n, 0, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)

    def source(d):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=index(p, d))
                                  for s, p in zip(sites, points)]
        moments = solve()["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])
        return (np.array([s["moment_nm3"] for s in moments])@np.array([1, 1j]))@frame.T

    base = source(0)
    slopes = [(source(h)-source(-h))/(2*h) for h in (1e-4, 5e-5)]

    def remainders(d):
        delta = source(d)-base
        return np.column_stack([np.zeros_like(base)]+[delta-d*s for s in slopes])

    return points@frame.T, remainders


def trial(points, sources, bg, d, vector):
    offset = R*np.array(vector)
    target = reference_modes(d, offset, 32, 16)
    sensitivity = np.linalg.norm(target-reference_modes(d, offset, 20, 12), 1)
    ref = continuum(d, 16)
    if not (sensitivity <= SHIFT[3] and np.all(abs(ref-continuum(d, 12)) <= SHIFT)):
        raise ArithmeticError("unresolved reference")
    ref[3] = target[M != 1].sum()

    def flux(count):
        def transform(k):
            return np.exp(-1j*k@points.T)@sources, None

        y, power, _ = radiation(transform, count, bg[count][0](d), offset=offset)
        return y, np.pad(power, ((0, 0), (20-count, 20-count)))

    y, power = flux(20)
    coarse, low = flux(12)
    rows = {}
    for i, key in enumerate(("linear", "remainder")):
        row = rows[key] = score(y[i], y[i]-coarse[i], power[i].tolist(), None, ref)
        diff = np.linalg.norm(power[i]-target, 1)
        change = np.linalg.norm(low[i]-power[i], 1)
        ok = change <= SHIFT[3]
        if i:
            step = np.linalg.norm(power[2]-power[1], 1)
            dy = y[2]-y[1]
            row.update(step_l1_W=step, step=dy.tolist())
            ok = ok and step <= SHIFT[3] and np.all(abs(dy) <= SHIFT)
        row["resolved"] = bool(row["resolved"] and ok)
        row["joint"] = bool(row["resolved"] and row["joint"] and diff <= CAP[3]
                            and abs(y[i, 3]-ref[3]) <= .05*ref[3])
        row.update(mode_l1_W=diff, mode_shift_W=change)
    return dict(offset_nm=offset.tolist(), keys=KEYS, ref=ref.tolist(),
                reference_shift_W=sensitivity, slope_shift=max(b[1] for b in bg.values()),
                rows=rows)


if __name__ == "__main__":
    with session() as run:
        bg = {i: background(run, i) for i in (12, 20)}
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 2, 5], [2, -1, 0])]:
            for n in (6, 7, 8):
                points, remainders = solve_grid(run, n, axis, x)
                for d in ([-.001, .001] if axis[0] == 0 else [-.001, .001, -.003, .003]):
                    sources = remainders(d)
                    for vector in ([.5, 0], [.6, .8]):
                        result = trial(points, sources, bg, d, vector)
                        print(json.dumps(dict(axis=axis, n=n, d=d, **result), allow_nan=False),
                              flush=True)
