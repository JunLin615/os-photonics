"""Against radial derivative references, #1110 registration 8230153373."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import axial
from graded_spatial import prepare, R
from radial_reference import reference


@lru_cache(None)
def slopes(d):
    def evaluate(delta, order, mean, gradient):
        return reference(532, R, d+delta*gradient, mean=1.5+.01j+delta*mean, order=order)["force"]

    return np.array([[(evaluate(h, order, a, b)-evaluate(-h, order, a, b))/(2*h)
                      for a, b in ((1, 0), (1j, 0), (0, 1))]
                     for h in (1e-5, 5e-6) for order in (12, 16)])


def trial(worker, axis, transverse, n, d):
    frame, _, _, sphere, solve, _, points, _, _, vol = prepare(worker, n, d, axis, transverse)
    profile = np.maximum(0, 2*np.linalg.norm(points, axis=1)/R-1)-17/32
    refs = slopes(d)
    ref = refs[-1]
    shift = np.max(abs(refs-ref), axis=0)
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = axial(worker, sphere=sphere, wavelength_nm=532, irradiance_W_m2=1000,
                    direction=frame[2], transverse=frame[0], spin=1, counter=1j)
        np.testing.assert_array_equal(points, out["points_nm"])
        field = np.array([s["material_field"] for s in solve()["moments"]])@np.array([1, 1j])
        frozen = (2*vol*(1.5+.01j+d*profile))*np.sum(out["gradient_N_nm3"].conj()*field, axis=1)
        results = {}
        for k, a, b in [("full", out["real_N"], out["imag_N"]), ("frozen", frozen.real, -frozen.imag)]:
            value = np.array([a.sum(), b.sum(), a@profile])
            valid = (shift <= 1e-26) & (np.minimum(abs(ref), abs(value)) > 1e-26)
            same = valid & (ref*value > 0)
            passed = same & (abs(value-ref) <= .05*abs(ref))
            results[k] = dict(value=value.tolist(), valid=valid.tolist(), same=same.tolist(),
                              passed=passed.tolist())
        yield dict(n=n, axis=axis, d=d, model=name, reference=ref.tolist(), shift=shift.tolist(),
                   axial_N=out["axial_N"], **results)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n in (6, 7, 8):
                for d in (-.001, .001):
                    for row in trial(worker, axis, transverse, n, d):
                        print(json.dumps(row, allow_nan=False), flush=True)
