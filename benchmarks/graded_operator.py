"""Synthetic comparison of polynomial interaction corrections on graded sites."""
import numpy as np
from os_photonics import session
from graded_projection import sample
from graded_spin import geometry, drive, index, target, R, observables
from radial_reference import reference


def trial(run, n, sites, d, diagonal, torque, force):
    case = geometry(n)
    case["sphere"]["site_indices"] = [
        dict(ijk=s["ijk"], n=index(s["center_nm"], d)) for s in sites]
    errors = []
    for corrected in (False, True):
        if corrected:
            case["sphere"].update(linear_correction=True, radial_correction=True,
                                  harmonic_correction=True, cubic_correction=True)
        out, z, x = drive(run, case, diagonal)
        frame = np.stack([x, np.cross(z, x), z])
        points = np.array([s["center_nm"] for s in out["moments"]])
        volume = np.array([s["material_volume_nm3"] for s in out["moments"]])
        E = np.array([s["material_field"] for s in out["moments"]])@np.array([1, 1j])
        exact = sample(points@frame.T, d)@frame

        def norm(field):
            return np.sqrt(volume@np.sum(abs(field)**2, axis=1))

        rel = norm(E-exact)/norm(exact)
        solved = out["momentum"]["longitudinal_N"]
        print("corrected", corrected, "rel_E", rel, "axial_N", solved)
        spin = observables(out, z, x, d, n, diagonal, torque)
        errors.append(np.r_[spin, abs(solved-force), rel])
    return errors, solved*force > 0


if __name__ == "__main__":
    with session() as run:
        grids = {n: drive(run, geometry(n), False)[0]["moments"] for n in (6, 7, 8)}
        rows = []
        signs = []
        for d in (-.001, .001):
            torque = target(run, d)
            force = reference(532, R, d, order=16)["force"]
            print("reference axial_N", force)
            for diagonal in (False, True):
                for n, grid in grids.items():
                    errors, sign = trial(run, n, grid, d, diagonal, torque, force)
                    rows.append(errors)
                    signs.append(sign)
        raw, corrected = np.array(rows).transpose(1, 0, 2)
        print("torque vs continuum, torque vs own, other power, force, relative field")
        print("improved", (corrected < raw).sum(axis=0))
        print("corrected passes", (corrected[:, :4] <= [1e-32, 1e-32, 1e-17, 3e-22]).sum(axis=0))
        print("corrected signs", sum(signs))
