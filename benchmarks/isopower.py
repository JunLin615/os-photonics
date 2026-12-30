"""Passive paired material changes at equal heating. #1110 comment 8231090891."""
import json

import numpy as np
from scipy.optimize import brentq
from os_photonics.spherical_layers import standing
from radial_reference import reference

LIMIT = np.array([1e-28, 1e-33, 1e-18, 1e-7])


def approximation(radius, wave, d):
    def layer(a, k, cells):
        result = standing(wavelength_nm=wave, radii_nm=radius*np.linspace(.5, 1, cells+1),
                          indices=a+1j*k+d*(np.r_[0., (np.arange(cells)+.5)/cells]-17/32),
                          order=16, nodes=28, angles_deg=[0, 90, 180],
                          counter=1j, irradiance_W_m2=1000, spin=1)
        return np.r_[result["axial_N"], result["torque_Nm"], result["net_W"],
                     result["amplitude"].ravel()]

    def fine(a, k):
        return (4*layer(a, k, 256)-layer(a, k, 128))/3

    return layer, fine


def profiles(radius, wave, d):
    layer, fine = approximation(radius, wave, d)

    def check(a, k):
        def ode(order):
            out = reference(wave, radius, d, mean=complex(a, k), order=order)
            watts = out["absorption"]*1e-15
            return np.r_[out["force"], watts*wave/(2*np.pi*299792458e9), watts,
                         out["amplitude"].ravel()]

        coarse = (4*layer(a, k, 128)-layer(a, k, 64))/3
        high = fine(a, k)
        low, ref = ode(12), ode(16)
        shifts = np.max(abs(np.array([coarse-high, high-ref, low-ref])), axis=0)
        return ref, np.r_[shifts[:3], max(shifts[3:])]

    target = fine(1.5, .01)[2].real
    original, base_shift = check(1.5, .01)
    for step in (-.0001, .0001, -.001, .001, -.003, .003):
        a = 1.5+step
        row = dict(radius_nm=radius, wave=wave, d=d, step=step,
                   original=original[:3].real.tolist(), target_W=target)

        def residual(k):
            return fine(a, k)[2].real-target

        if residual(.009)*residual(.011) > 0:
            yield dict(row, status="unbracketed")
            continue
        k = brentq(residual, .009, .011, xtol=1e-15)
        ref, shift = check(a, k)
        shift = np.maximum(shift, base_shift)
        error = abs(ref-original)
        status = "same"
        if (not np.all(shift[:3] <= LIMIT[:3])
                or min(abs(original[0]), abs(ref[0])) <= LIMIT[0]):
            status = "unresolved"
        elif not np.all(error[1:3] <= LIMIT[1:3]):
            status = "mismatch"
        elif original[0].real*ref[0].real < 0:
            status = "opposite"
        yield dict(row, status=status, index=[a, k], changed=ref[:3].real.tolist(),
                   shift=shift.tolist(), difference=error.tolist(),
                   amplitude="unresolved" if shift[3] > LIMIT[3] else
                   "within" if max(error[3:]) <= 1e-4 else "outside")


if __name__ == "__main__":
    for radius, wave in [(142.08, 532), (142.06, 532), (142.10, 532),
                         (142.08, 488), (142.08, 561)]:
        for d in (-.001, .001):
            for row in profiles(radius, wave, d):
                print(json.dumps(row, allow_nan=False), flush=True)
