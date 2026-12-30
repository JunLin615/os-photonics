"""Homogeneous amplitude plus matched difference, #1110 comment 8224433687."""
import json
from itertools import product

import numpy as np
from os_photonics import session
from os_photonics.ball_contrast import contrast
from graded_spatial import prepare, score, continuum, SHIFT, KEYS, K, R, sample
from graded_spectrum import radiation


def uniform(run, count):
    u = np.polynomial.legendre.leggauss(count)[0]
    bg = run(dict(task="mie", radius_nm=R, n=[1.5, .01], wavelength_nm=532,
                  force_irradiance_W_m2=1000, counter=dict(amplitude=[0, 1]),
                  max_order=12, angles_deg=np.rad2deg(np.arccos(u)).tolist()))["result"]["standing"]
    flux = radiation(lambda k: (np.zeros_like(k, complex), None), count, bg)[0][0]
    if not np.all(abs(flux-continuum(0, 16)) <= SHIFT):
        raise ArithmeticError("unresolved homogeneous reference")
    return bg


def trial(run, bg, n, d, axis, x):
    frame, ref, shift, sphere, solve, sites, points, eps, field, vol = prepare(
        run, n, d, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    p = points@frame.T

    def computed():
        moments = solve()["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])
        np.testing.assert_array_equal(vol, [s["material_volume_nm3"] for s in moments])
        return (np.array([s["material_field"] for s in moments])@np.array([1, 1j]))@frame.T

    fields = (field@frame.T, computed())
    del sphere["site_indices"]
    baseline = (sample(p, 0), computed())
    rows = evaluate(bg, p, vol, eps, fields, baseline, ref)
    return dict(axis=axis, n=n, d=d, keys=KEYS, ref=ref.tolist(), shift=shift.tolist(), rows=rows)


def evaluate(bg, p, vol, eps, fields, baseline, ref, degrees=(None, 6)):
    base_eps = np.full_like(eps, (1.5+.01j)**2)

    def heat(e, perm):
        return K*1e-15*((vol*perm.imag)@np.sum(abs(e)**2, axis=1))

    local = [bg[20]["absorption_nm2"]*1e-15+heat(a, eps)-heat(b, base_eps)
             for a, b in zip(fields, baseline)]
    rows = {}
    for degree in degrees:
        def transform(k):
            columns = [contrast(points_nm=p, weights_nm3=vol, radius_nm=R,
                                wavevectors_per_nm=k, material=eps, background=base_eps,
                                field=a, reference_field=b, degree=degree)
                       for a, b in zip(fields, baseline)]
            return np.column_stack(columns), None

        coarse = radiation(transform, 12, bg[12])[0]
        y, power, _ = radiation(transform, 20, bg[20])
        block = rows["direct" if degree is None else "sixth"] = {}
        for i, key in enumerate(("sampled", "corrected")):
            row = block[key] = score(y[i], y[i]-coarse[i], power[i].tolist(), local[i], ref)
            row["net_minus_heat_W"] = y[i, 2]-local[i]
    return rows


if __name__ == "__main__":
    with session() as run:
        bg = {i: uniform(run, i) for i in (12, 20)}
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                        ([1, 2, 3], [2, -1, 0]), ([2, -3, 1], [3, 2, 0])]:
            gradients = [-.001, .001]
            if axis == [2, -3, 1]:
                gradients.extend([-.0015, .0015])
            for d, n in product(gradients, (6, 7, 8)):
                print(json.dumps(trial(run, bg, n, d, axis, x), allow_nan=False), flush=True)
