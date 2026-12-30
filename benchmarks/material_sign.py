"""Self-consistent response to frozen-field search directions. #1110 comment 8230084236."""
import json
import numpy as np
from os_photonics import session
from os_photonics.pair_recoil import integrate
from graded_spatial import prepare, SHIFT
from graded_recoil import read


def trial(worker, axis, transverse, n, d):
    frame, ref, _, sphere, solve, sites, p, _, _, vol = prepare(worker, n, d, axis, transverse)
    points = p@frame.T
    base = np.array([complex(*s["n"]) for s in sphere["site_indices"]])
    args = dict(points_nm=points, wavelength_nm=532, irradiance_W_m2=1000, counter=1j, spin=1)

    def evaluate(index, gradient=False):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[v.real, v.imag]) for s, v in zip(sites, index)]
        moments = solve()["moments"]
        np.testing.assert_array_equal(p, [s["center_nm"] for s in moments])
        field = (np.asarray([s["material_field"] for s in moments])@np.array([1, 1j]))@frame.T
        density = field*((index**2-1)*vol)[:, None]
        out = integrate(**args, polarization_nm3=density, axial_gradient=gradient)
        force = out["force_N"][2]
        replay = read(points, density, 1)[0][0]
        if abs(force-replay) > SHIFT[0]:
            raise ArithmeticError("angular mismatch")
        if gradient:
            local = field*(2*index*vol)[:, None]
            return force, np.sum(out["gradient_N_nm3"].conj()*local, axis=1).real
        return force, replay

    for name in ("raw", "corrected"):
        if name == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        initial, slope = evaluate(base, True)
        sign = np.sign(initial)
        patterns = dict(site=-sign*np.sign(slope), uniform=np.full(len(slope), -sign*np.sign(slope.sum())))
        for pattern, direction in patterns.items():
            for step in (1e-6, 1e-4, 1e-3):
                force, check = evaluate(base+step*direction)
                weak = min(abs(initial), abs(force), abs(check)) <= SHIFT[0]
                yield dict(axis=axis, n=n, d=d, method=name, reference_N=ref[0], original_N=initial,
                           pattern=pattern, step=step, direction=direction.astype(int).tolist(),
                           predicted_N=step*(slope@direction), change_N=force-initial,
                           force_N=force, angular_N=check, status="weak" if weak else
                           "reversed" if sign*force < 0 else "same")


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n in (6, 7, 8):
                for d in (-.001, .001):
                    for row in trial(worker, axis, transverse, n, d):
                        print(json.dumps(row, allow_nan=False), flush=True)
