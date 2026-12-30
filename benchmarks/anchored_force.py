"""One-point material derivative anchored on a sphere. #1110 comment 8230205395."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import axial
from graded_spin import geometry, R, index
from radial_reference import reference


@lru_cache(None)
def continuum(wave, d):
    def force(x, order):
        return reference(wave, R, x, order=order)["force"]
    base = np.array([force(0., l) for l in (12, 16)])
    target = np.array([force(d, l) for l in (12, 16)])
    derivatives = [(force(d+h, l)-force(d-h, l))/(2*h)
                   for l in (12, 16) for h in (1e-5, 5e-6)]
    return base, target, np.asarray(derivatives)


def trial(worker, axis, transverse, n, d, wave, held):
    z = axis/np.linalg.norm(axis)
    x = transverse/np.linalg.norm(transverse)
    frame = np.stack([x, np.cross(z, x), z])
    case = dict(geometry(n), wavelength_nm=wave)
    sphere = case["sphere"]
    initial = worker(case)["result"]
    if initial["status"] != "converged":
        raise ArithmeticError(initial["status"])
    sites = initial["moments"]
    points = np.array([s["center_nm"] for s in sites])
    sphere["site_indices"] = [dict(ijk=s["ijk"], n=index(p, d)) for s, p in zip(sites, points)]
    profile = np.maximum(0, 2*np.linalg.norm(points, axis=1)/R-1)-17/32
    base, target, deriv = continuum(wave, d)
    ref = target[-1]
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = axial(worker, sphere=sphere, wavelength_nm=wave, irradiance_W_m2=1000,
                    direction=frame[2], transverse=frame[0], spin=1, counter=1j)
        np.testing.assert_array_equal(points, out["points_nm"])
        slope = out["real_N"]@profile
        valid = max(abs(deriv-deriv[-1])) <= 1e-26 and min(abs(slope), abs(deriv[-1])) > 1e-26
        scores = {}
        for key, force in (("direct", out["axial_N"]), ("anchor", base[-1]+d*slope)):
            shift = max(abs(np.diff(target)[0]), abs(np.diff(base)[0]) if key == "anchor" else 0.)
            resolved = shift <= 1e-28 and min(abs(ref), abs(force)) > 1e-28
            same = resolved and force*ref > 0
            scores[key] = dict(force_N=force, error_N=force-ref, resolved=bool(resolved), same=bool(same),
                               passed=bool(same and abs(force-ref) <= min(.05*abs(ref), 3e-22)))
        yield dict(axis=axis, n=n, d=d, wave=wave, held=held, method=name, base_N=base.tolist(),
                   reference_N=target.tolist(), derivatives_N=deriv.tolist(), slope_N=slope,
                   derivative_pass=bool(valid and abs(slope-deriv[-1]) <= .05*abs(deriv[-1])),
                   scores=scores)


def cases():
    for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                             ([1, 2, 3], [2, -1, 0])]:
        for n in (6, 7, 8):
            for d in (-.001, .001):
                yield axis, transverse, n, d, 532, False
    for n in (6, 8):
        for d in (-.003, .003, -.01, .01):
            for wave in (488, 532, 561):
                yield [2, -3, 1], [3, 2, 0], n, d, wave, True


if __name__ == "__main__":
    with session() as worker:
        for case in cases():
            for row in trial(worker, *case):
                print(json.dumps(row, allow_nan=False), flush=True)
