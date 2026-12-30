"""Midpoint strata vs continuous integration. #1110 comment 8230872608."""
from itertools import product
import json
import numpy as np
from os_photonics.spherical_layers import standing
from radial_reference import reference

ANGLES = [0, 17, 45, 83, 90, 129, 164, 180]
LIMIT = [1e-28, 1e-33, 1e-18, 1e-7]


def trial(r, wave, d, start):
    def layered(n, l, nodes):
        edges = np.linspace(.5, 1, n+1)
        g = np.r_[0., (np.arange(n)+.5)/n]-17/32
        out = standing(wavelength_nm=wave, radii_nm=r*edges, indices=1.5+.01j+d*g,
                       order=l, nodes=nodes, angles_deg=ANGLES, counter=1j,
                       irradiance_W_m2=1000, spin=1)
        return np.r_[out["axial_N"], out["torque_Nm"], out["net_W"], out["amplitude"].ravel()]

    def ode(l):
        out = reference(wave, r, d, order=l, angles_deg=ANGLES)
        watts = out["absorption"]*1e-15
        return np.r_[out["force"], watts*wave/(2*np.pi*299792458e9), watts,
                     out["amplitude"].ravel()]

    def difference(x, y):
        err = abs(x-y)
        return [*err[:3], max(err[3:])]

    estimates = []
    for l, nodes in ((12, 20), (16, 28)):
        a, b, c = [layered(n, l, nodes) for n in (start, 2*start, 4*start)]
        estimates.append(((4*b-a)/3, (4*c-b)/3))
    coarse, fine = estimates
    low, ref = ode(12), ode(16)
    shifts = [difference(*coarse), difference(*fine), difference(coarse[1], fine[1]),
              difference(low, ref), difference(fine[1], ref)]
    passed = np.all(np.asarray(shifts) <= LIMIT, axis=0)
    delta = (fine[1][3:]-ref[3:]).reshape(-1, 2)
    values = fine[1][:3].real
    target = ref[:3].real
    original = ((np.maximum(shifts[2][:3], shifts[3][:3]) <= LIMIT[:3])
                & (np.maximum(shifts[0][:3], shifts[1][:3]) <= LIMIT[:3])
                & (np.minimum(abs(values), abs(target)) > LIMIT[:3])
                & (values*target > 0) & (abs(values-target) <= .05*abs(target))
                & (abs(values-target) <= [3e-22, 1e-32, 3e-17]))
    return dict(original=original.tolist(), first_layers=start, radius_nm=r, wave=wave, d=d, angles_deg=ANGLES, shifts=shifts,
                reference=ref[:3].real.tolist(), estimate=fine[1][:3].real.tolist(),
                amplitude_error=np.stack((delta.real, delta.imag), axis=2).tolist(),
                passed=passed.tolist())


if __name__ == "__main__":
    for grid in [((127, 159), (505, 594), (-.006, .006, -.025, .025)),
                 ((136, 153), (473, 578), (-.015, .015)),
                 ((142.08,), (532,), (-.004, .004, -.012, .012, -.001, .001, 0.)),
                 ((147,), (499, 621), (-.03, .03))]:
        for args in product(*grid):
            for start in (16, 32, 64):
                print(json.dumps(trial(*args, start), allow_nan=False), flush=True)
