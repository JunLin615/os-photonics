"""Synthetic transverse force from a weak index tilt in a circular standing wave."""
import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import amplitudes, first_moment
from os_photonics.graded_sidebands import derivative
from graded_spin import geometry, R
from radial_reference import reference

N = 1.5+.01j
D = .001
K = 2*np.pi/532
SCALE = 1e-15/299792458


def continuum(spin, radial, polar, azimuth, outgoing):
    m, mu, w, slope = derivative(radius_nm=R, wavelength_nm=532, core=N, edge=N,
                                 spin=spin, counter=1j, harmonics=[1], radial=radial,
                                 polar=polar, azimuth=azimuth, outgoing=outgoing)
    S1, S2 = reference(532, R, 0, angles_deg=np.rad2deg(np.arccos(mu)))["amplitude"].T
    base = np.zeros((len(mu), 3, 2), complex)
    base[:, 1] = (1j/K/np.sqrt(2))*np.column_stack([S2, 1j*spin*S1])
    change = np.zeros_like(base)
    change[:, [0, 2]] = D*slope
    return -2*SCALE*first_moment([m[0], spin, m[1]], mu, w, base, change)


def recoil(run, n, spin, d, sites):
    case = geometry(n)
    labels = [dict(ijk=s["ijk"], n=[N.real+d*s["center_nm"][0]/R, N.imag]) for s in sites]
    case["sphere"].update(linear_correction=True, radial_correction=True, site_indices=labels,
                          harmonic_correction=True, cubic_correction=True)
    case["polarization"] = (np.array([[1, 0], [0, spin], [0, 0]])/np.sqrt(2)).tolist()
    out = run(case)["result"]
    if out["status"] != "converged":
        raise ArithmeticError(out["status"])
    m, mu, w, F = amplitudes(moments=out["moments"], wavelength_nm=532,
                              direction=[0, 0, 1], nodes=16, cutoff=20)
    lab = F*(1j**m)[None, :, None]
    delta = SCALE*(first_moment(m, mu, w, lab, lab)-out["momentum"]["scattered_first_nm2"])
    if not np.linalg.norm(delta) <= 1e-29:
        raise ArithmeticError("modal recoil mismatch")
    return np.array(out["momentum"]["force_N"]), np.linalg.norm(delta)


if __name__ == "__main__":
    with session() as run:
        grids = {n: run(geometry(n))["result"]["moments"] for n in (6, 7, 8)}
        for spin in (-1, 1):
            coarse = continuum(spin, 6, 8, 15, 8)
            fine = continuum(spin, 8, 10, 19, 12)
            print("spin", spin, "continuous linear N", fine, "refinement N", fine-coarse)
            if not np.linalg.norm(fine-coarse) <= 1e-25:
                raise ArithmeticError("reference unresolved")
            for n, sites in grids.items():
                minus, a = recoil(run, n, spin, -D, sites)
                plus, b = recoil(run, n, spin, D, sites)
                odd = (plus-minus)/2
                err = abs(odd[:2]-fine[:2])
                print(n, "odd N", odd, "closure N", max(a, b), "rel", err/abs(fine[:2]))
                print("abs, rel, sign", err <= 3e-22, err <= .05*abs(fine[:2]), odd[:2]*fine[:2] > 0)
