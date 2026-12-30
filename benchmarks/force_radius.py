"""Synthetic source perturbations. #1110 comment 8230054010."""
import json
import numpy as np
from os_photonics import session
from os_photonics.pair_recoil import integrate
from graded_spatial import prepare, SHIFT
from graded_recoil import read


def trial(worker, axis, transverse, n, d):
    frame, ref, _, sphere, solve, _, p, _, _, _ = prepare(worker, n, d, axis, transverse)
    points = p@frame.T
    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        moments = solve()["moments"]
        np.testing.assert_array_equal(p, [s["center_nm"] for s in moments])
        density = 4*np.pi*((np.asarray([s["moment_nm3"] for s in moments])@np.array([1, 1j]))@frame.T)
        args = dict(points_nm=points, wavelength_nm=532, irradiance_W_m2=1000, counter=1j, spin=1)
        result = integrate(**args, polarization_nm3=density, axial_gradient=True)
        force = result["force_N"][2]
        sign = np.sign(force)
        gradient = result["gradient_N_nm3"]
        gain = np.linalg.norm(gradient)
        direction = -sign*gradient/gain
        for relative in (1e-8, 1e-6, 1e-4, 1e-2):
            radius = relative*np.linalg.norm(density)
            linear = gain*radius
            remainder = result["quadratic_N_nm6"]*radius**2
            bound = abs(force)-linear-remainder
            change = density+radius*direction
            trial_force = integrate(**args, polarization_nm3=change)["force_N"][2]
            replay = [read(points, change, i)[0][0] for i in (0, 1)]
            if max(abs(trial_force-v) for v in replay) > SHIFT[0]:
                raise ArithmeticError("unresolved angular replay")
            if abs(trial_force-force+sign*linear) > remainder+1e-32:
                raise ArithmeticError("unresolved remainder")
            if abs(force) <= SHIFT[0]:
                status = "weak"
            elif bound > SHIFT[0]:
                status = "preserved"
            elif all(sign*v < -SHIFT[0] for v in [trial_force]+replay):
                status = "reversed"
            else:
                status = "unresolved"
            yield dict(axis=axis, n=n, d=d, method=name, reference_N=ref[0], force_N=force,
                       relative=relative, radius_nm3=radius, linear_N=linear, remainder_N=remainder,
                       lower_signed_N=bound, trial_N=trial_force, replay_N=replay, status=status)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n in (6, 7, 8):
                for d in (-.001, .001):
                    for row in trial(worker, axis, transverse, n, d):
                        print(json.dumps(row, allow_nan=False), flush=True)
