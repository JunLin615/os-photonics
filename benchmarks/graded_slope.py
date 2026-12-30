"""Synthetic gradient comparison for half-core ramps and transverse tilts."""
import numpy as np
from os_photonics import session
from os_photonics.graded_sensitivity import quadrature, kernel
from graded_spin import R, geometry
from radial_reference import reference

N = 1.5+.01j
ANGLES = (45, 90, 135)
H = 1e-4
K = 2*np.pi/532


def receivers():
    for theta in np.deg2rad(ANGLES):
        s, c = np.sin(theta), np.cos(theta)
        yield np.array([s, 0, c]), np.array([c, 0, -s])


def profiles(points):
    r = np.linalg.norm(points, axis=1)
    return np.stack([np.maximum(0, 2*r/R-1)-17/32, points[:, 0]/R])


def continuum(*counts):
    points, weights = quadrature(R, *counts)
    modes = profiles(points)*weights*2*N
    values = [modes@kernel(points_nm=points, wavelength_nm=532, radius_nm=R,
                           core=N, edge=N, counter=1j, direction=u, analyzer=a)
              for u, a in receivers()]
    return np.array(values).T


def grid(run, cells):
    case = geometry(cells)
    sphere = case["sphere"]
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)

    def solve():
        out = run(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out["moments"]

    sites = solve()
    points = np.array([s["center_nm"] for s in sites])

    def amplitude(indices):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[n.real, n.imag])
                                  for s, n in zip(sites, indices)]
        moments = np.array([s["moment_nm3"] for s in solve()])@np.array([1, 1j])
        return -1j*K**3*np.array([np.exp(-1j*K*(points@u))@(moments@a)
                                   for u, a in receivers()])

    return np.array([(amplitude(N+H*g)-amplitude(N-H*g))/(2*H) for g in profiles(points)])


if __name__ == "__main__":
    coarse = continuum(8, 10, 17)
    fine = continuum(10, 12, 21)
    radial = [reference(532, R, d, angles_deg=ANGLES)["amplitude"][:, 1] for d in (-H, H)]
    err = [np.max(abs(coarse-fine)), np.max(abs(fine[0]-(radial[1]-radial[0])/(2*H)))]
    print("reference slopes (radial, tilt)", fine)
    print("quadrature and external difference", *err)
    if not (err[0] <= 1e-7 and err[1] <= 1e-6):
        raise ArithmeticError("reference comparison")
    with session() as run:
        for cells in (6, 7, 8):
            delta = abs(grid(run, cells)-fine)
            print("cells", cells, "absolute errors", delta, "passes", (delta <= .01).sum(axis=1))
