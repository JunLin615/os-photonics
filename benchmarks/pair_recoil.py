"""Analytic angular integration versus the voxel angular readouts. #1110 comment 8229992674."""
import json
from itertools import product
import numpy as np
from os_photonics import session
from os_photonics.pair_recoil import integrate
from graded_recoil import read
from graded_spatial import prepare, score, SHIFT, CAP


def trial(worker, axis, transverse, n, d):
    frame, ref, sensitivity, sphere, solve, _, p, _, _, _ = prepare(worker, n, d, axis, transverse)
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = solve()
        moments = out["moments"]
        np.testing.assert_array_equal(p, [s["center_nm"] for s in moments])
        density = 4*np.pi*((np.asarray([s["moment_nm3"] for s in moments])@np.array([1, 1j]))@frame.T)
        exact = integrate(points_nm=p@frame.T, polarization_nm3=density, wavelength_nm=532,
                          irradiance_W_m2=1000, counter=1j, spin=1)
        (low, _), (high, power) = [read(p@frame.T, density, i) for i in (0, 1)]
        f, t = exact["force_N"], exact["torque_vector_Nm"]
        y = np.r_[f[2], t[2], exact["net_W"], high[3], f[:2], t[:2]]
        budget = np.r_[SHIFT, np.repeat(SHIFT[:2], 2)]
        shift = np.maximum(abs(y-high), abs(high-low))
        result = score(y[:4], shift[:4], power.tolist(), out["absorption_nm2"]*1e-15, ref)
        vector = (result["joint"] and np.linalg.norm(f[:2]) <= CAP[0]
                  and np.linalg.norm(t[:2]) <= CAP[1] and np.all(shift <= budget))
        yield dict(axis=axis, n=n, d=d, method=name, ref=ref.tolist(), sensitivity=sensitivity.tolist(),
                   result=result, full_pass=bool(vector), matched=bool(np.all(shift <= budget)),
                   vector=y.tolist(), discrepancy=(y-high).tolist(), angular_shift=(high-low).tolist(),
                   scattering_difference_W=exact["scattering_W"]-power.sum())


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n, d in product((6, 7, 8), (-.001, .001)):
                for row in trial(worker, axis, transverse, n, d):
                    print(json.dumps(row, allow_nan=False), flush=True)
