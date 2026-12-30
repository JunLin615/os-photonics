"""Full torque and energy material slopes. #1110 comment 8230244070."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import axial
from graded_spatial import prepare, R, OMEGA
from radial_reference import reference


@lru_cache(None)
def slopes(d):
    def absorption(delta, order, mean, gradient):
        return 1e-15*reference(532, R, d+delta*gradient, mean=1.5+.01j+delta*mean,
                               order=order)["absorption"]

    return np.array([[(absorption(h, order, a, b)-absorption(-h, order, a, b))/(2*h)
                      for a, b in ((1, 0), (1j, 0), (0, 1))]
                     for h in (1e-5, 5e-6) for order in (12, 16)])


def trial(worker, axis, transverse, n, d):
    frame, _, _, sphere, _, _, points, _, _, _ = prepare(worker, n, d, axis, transverse)
    profile = np.maximum(0, 2*np.linalg.norm(points, axis=1)/R-1)-17/32
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = axial(worker, sphere=sphere, wavelength_nm=532, irradiance_W_m2=1000,
                    direction=frame[2], transverse=frame[0], spin=1, counter=1j, flux_gradients=True)
        np.testing.assert_array_equal(points, out["points_nm"])
        results = {}
        for unit, limit, divisor in (("Nm", 1e-33, OMEGA), ("W", 1e-18, 1.)):
            refs = slopes(d)/divisor
            ref = refs[-1]
            shift = np.max(abs(refs-ref), axis=0)
            a, b = out["real_"+unit], out["imag_"+unit]
            value = np.array([a.sum(), b.sum(), a@profile])
            valid = (shift <= limit) & (np.minimum(abs(ref), abs(value)) > limit)
            same = valid & (ref*value > 0)
            passed = same & (abs(value-ref) <= .05*abs(ref))
            results[unit] = dict(value=value.tolist(), reference=ref.tolist(), shift=shift.tolist(),
                                 valid=valid.tolist(), same=same.tolist(), passed=passed.tolist())
        yield dict(n=n, axis=axis, d=d, model=name, net_W=out["net_W"], torque_Nm=out["torque_Nm"],
                   **results)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n in (6, 7, 8):
                for d in (-.001, .001):
                    for row in trial(worker, axis, transverse, n, d):
                        print(json.dumps(row, allow_nan=False), flush=True)
