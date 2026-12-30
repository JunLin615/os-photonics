"""Fixed oblique sampling of a synthetic rotating index gradient."""
import numpy as np
from os_photonics import session
from os_photonics.transverse_roll import fit
from graded_spin import R, geometry
from transverse_force import N, D, continuum

Z = np.array([1., 2., 3.])/np.sqrt(14)
X = np.array([2., -1., 0.])/np.sqrt(5)
Y = np.cross(Z, X)


def forces(run, n, angles):
    case = geometry(n)
    case.update(direction=Z.tolist(), polarization=(np.column_stack((X, Y))/np.sqrt(2)).tolist())
    sphere = case["sphere"]
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)

    def solve():
        out = run(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out

    sites = solve()["moments"]
    points = np.array([s["center_nm"] for s in sites])
    rows = []
    for theta in np.deg2rad(angles):
        g = points@(X*np.cos(theta)+Y*np.sin(theta))/R
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[N.real+D*v, N.imag])
                                  for s, v in zip(sites, g)]
        rows.append(np.stack((X, Y))@solve()["momentum"]["force_N"])
    return np.array(rows)


if __name__ == "__main__":
    ref = continuum(1, 8, 10, 19, 12)[:2]
    print("reference N", ref)
    with session() as run:
        for n in (6, 7, 8):
            angles = [0, 90, 180, 270]
            data = forces(run, n, angles+[45])
            out = fit(roll_deg=angles, force_xy_N=data[:4], error_xy_N=np.full((4, 2), 1e-25),
                      predict_deg=[45])
            estimate = np.array([data[0], (data[0]-data[2])/2, out["coefficients_N"][1]])
            print(n, "constant, corotating, counterrotating N", out["coefficients_N"])
            print("direct, paired, fitted N", estimate, "relative", abs(estimate/ref-1))
            print("sign", estimate*ref > 0, "5%", abs(estimate/ref-1) <= .05)
            held = abs(data[-1]-out["predicted_N"][0])
            print("held N", held, "pass", held <= 1e-24)
            radius = out["coefficient_error_N"][1]
            print("radii N", radius, out["prediction_error_N"][0])
            print("worst 5%", abs(estimate[-1]-ref)+radius <= .05*abs(ref),
                  "worst held", held+out["prediction_error_N"][0]+1e-25 <= 1e-24)
