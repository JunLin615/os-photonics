"""Nonlinear site material trial, #1110 comment 8224510464."""
import json
from itertools import product
import numpy as np

from os_photonics import session
from os_photonics.graded_sensitivity import quadrature
from os_photonics.profile_projection import passive_sites
from graded_contrast import evaluate, uniform
from graded_spatial import prepare, sample, R, KEYS

HOST = 1.5+.01j


def material(sites, vol, d, degree, counts):
    pts, w = quadrature(R, *counts)

    def profile(points):
        return HOST+d*(np.maximum(0, 2*np.linalg.norm(points, axis=1)/R-1)-17/32)

    return passive_sites(sites_nm=sites, volumes_nm3=vol, sampled_index=profile(sites),
                         points_nm=pts, weights_nm3=w, index=profile(pts),
                         host_index=HOST, degree=degree, center_nm=[0]*3, radius_nm=R)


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

    original = computed()
    del sphere["site_indices"]
    baseline = (sample(p, 0), computed())

    def compare(perm, solved):
        return evaluate(bg, p, vol, perm, (field@frame.T, solved), baseline, ref,
                        degrees=(None,))["direct"]

    rows = dict(original=compare(eps, original))
    for degree in (4, 6):
        a, b = [material(points, vol, d, degree, counts)
                for counts in ((8, 10, 17), (10, 12, 21))]
        indices = b["indices"]
        diff = float(max(abs(indices**2-a["indices"]**2)))
        if not (diff <= 1e-10 and b["condition"] <= 1e8):
            raise ArithmeticError("unresolved effective material")
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[v.real, v.imag])
                                  for s, v in zip(sites, indices)]
        row = rows[str(degree)] = compare(indices**2, computed())
        limits = sorted([HOST.real+d*t/32 for t in (-17, 15)])
        row.update(epsilon_shift=diff, condition=b["condition"],
                   rms_change=b["rms_epsilon_change"],
                   real_excess=max(0., limits[0]-min(indices.real), max(indices.real)-limits[1]))
    return dict(n=n, d=d, axis=axis, keys=KEYS, ref=ref.tolist(), shift=shift.tolist(), rows=rows)


if __name__ == "__main__":
    with session() as run:
        bg = {i: uniform(run, i) for i in (12, 20)}
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                        ([1, 2, 3], [2, -1, 0]), ([1, 2, 5], [2, -1, 0])]:
            gradients = [-.001, .001]
            if axis == [1, 2, 5]:
                gradients.extend([-.002, .002])
            for d, n in product(gradients, (6, 7, 8)):
                print(json.dumps(trial(run, bg, n, d, axis, x), allow_nan=False), flush=True)
