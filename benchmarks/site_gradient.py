"""Attribute errors in the frozen #903 receiver derivatives."""
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import receiver
from os_photonics.graded_interior import electric
from graded_slope import N, R, K, grid, continuum, receivers, profiles, geometry


def split(run, n):
    case = geometry(n)
    case["sphere"].update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
    rows = []
    for u, c in receivers():
        out = receiver(run, case, direction=u, analyzer=c)
        pts = out["points_nm"]
        args = dict(wavelength_nm=532, radius_nm=R, core=N, edge=N)
        E = electric(points_nm=pts, counter=1j, **args)
        frame = np.stack([c, np.cross(-u, c), -u])
        A = electric(points_nm=pts@frame.T, **args)@frame
        dE, dA = out["forward"]-E, out["reverse"]-A
        G = profiles(pts)
        factor = -1j*K**3/(4*np.pi)*2*N*out["volumes_nm3"]
        parts = np.array([G@(factor*np.sum(a*b, axis=1))
                          for a, b in [(E, A), (dE, A), (E, dA), (dE, dA)]])
        np.testing.assert_allclose(parts.sum(axis=0), G@out["dS_dn"], atol=1e-12, rtol=0)
        rows.append(parts)
    return np.stack(rows, axis=2)


if __name__ == "__main__":
    fine = continuum(10, 12, 21)
    with session() as run:
        for n in (6, 7, 8):
            rows = split(run, n)
            error = np.max(abs(rows.sum(axis=0)-grid(run, n)))
            print("cells", n, "max central difference", error)
            if not error <= 1e-6:
                raise ArithmeticError("reciprocity mismatch")
            rows[0] -= fine
            print("complex errors: sampling, forward, receiver, product", rows)
            print("passes by profile (sampling, total)",
                  (abs(rows[0]) <= .01).sum(axis=1), (abs(rows.sum(axis=0)) <= .01).sum(axis=1))
