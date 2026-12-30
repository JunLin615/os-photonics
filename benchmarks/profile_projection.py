"""Estimate unresolved profile moments in a fixed receiver derivative."""
import numpy as np
from os_photonics import session
from os_photonics.graded_sensitivity import kernel, quadrature
from os_photonics.profile_projection import project
from os_photonics.site_sensitivity import receiver
from graded_slope import N, R, geometry, receivers


def integration(kink, radial, polar, azimuth):
    # Rescale the two quadrature intervals independently around the kink.
    pts, w = quadrature(R, radial, polar, azimuth)
    t = np.linalg.norm(pts, axis=1)/R
    slope = np.where(t < .5, 2*kink, 2*(1-kink))
    ratio = (kink+(t-.5)*slope)/t
    return pts*ratio[:, None], w*slope*ratio**2


def profiles(wave, points):
    t = np.linalg.norm(points, axis=1)/R
    z = (points[:, 0]+1j*points[:, 1])/R
    if wave == 532:
        return np.array([np.maximum(0, 2*t-1)-17/32, z.real])
    return np.array([np.maximum(0, (t-.7)/.3), (z**4).real])


def reference(wave, counts):
    pts, w = integration(.5 if wave == 532 else .7, *counts)
    G = profiles(wave, pts)
    slopes = [G@(w*2*N*kernel(points_nm=pts, wavelength_nm=wave, radius_nm=R,
                              core=N, edge=N, counter=1j, direction=u, analyzer=c))
              for u, c in receivers()]
    return np.array(slopes).T, pts, w, G


def trial(run, wave, n, ref, points, weights, G):
    case = geometry(n)
    case["wavelength_nm"] = wave
    case["sphere"].update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
    rows = [receiver(run, case, direction=u, analyzer=c) for u, c in receivers()]
    sites = rows[0]["points_nm"]
    samples = profiles(wave, sites)
    derivatives = np.stack([row["dS_dn"] for row in rows], axis=1)
    effective = []
    for g, h in zip(samples, G):
        fit = project(sites_nm=sites, volumes_nm3=rows[0]["volumes_nm3"], samples=g,
                      points_nm=points, weights_nm3=weights, values=h,
                      center_nm=[0, 0, 0], radius_nm=R, degree=4)
        np.testing.assert_allclose(fit["target"], fit["achieved"], atol=1e-6, rtol=0)
        effective.append(fit["effective"])
        print("condition, rms", fit["condition"], fit["rms_change"])
    raw = abs(samples@derivatives-ref)
    adjusted = abs(np.array(effective)@derivatives-ref)
    print(wave, n, "raw", raw, "projected", adjusted)
    print("pass before/after, improved", *(test.sum(axis=1) for test in
          (raw <= .01, adjusted <= .01, adjusted < raw)))


if __name__ == "__main__":
    with session() as run:
        for wave in (532, 633):
            coarse = reference(wave, (8, 10, 19))[0]
            fine = reference(wave, (10, 12, 23))
            delta = np.max(abs(coarse-fine[0]))
            print(wave, "refinement", delta)
            if not delta <= 1e-7:
                raise ArithmeticError("unresolved reference")
            for n in ((6, 7, 8) if wave == 532 else (6,)):
                trial(run, wave, n, *fine)
