"""Maxwell stress on two vacuum surfaces. #1110 comment 8230944513."""
from functools import lru_cache
from itertools import product
import json

import numpy as np
from os_photonics.spherical_layers import coefficients
from os_photonics.vacuum_stress import integrate
from radial_reference import reference


AXIS = np.array([-1, 2, 2])/3
X = np.array([2, 1, 0])/np.sqrt(5)
LIMIT = np.array([1e-28, 1e-33, 1e-18])


@lru_cache(6)
def terms(radius, wave, d, n, order):
    r = radius*np.linspace(.5, 1, n+1)
    g = np.r_[0., (np.arange(n)+.5)/n]-17/32
    a, b = coefficients(wavelength_nm=wave, radii_nm=r, indices=1.5+.01j+d*g, order=order)
    return [dict(l=i+1, a=[u.real, u.imag], b=[v.real, v.imag])
            for i, (u, v) in enumerate(zip(a, b))]


def trial(radius, wave, d, spin):
    def target(order):
        ref = reference(wave, radius, d, order=order)
        power = ref["absorption"]*1e-15
        torque = spin*power*wave/(2*np.pi*299792458e9)
        return np.r_[ref["force"]*AXIS, torque*AXIS, power]

    def surface(n, order, ratio, nodes):
        result = integrate(source="synthetic", terms=terms(radius, wave, d, n, order),
                           wavelength_nm=wave, irradiance_W_m2=1000, object_nm=radius,
                           surface_nm=ratio*radius, nodes=nodes, counter=[0, 1],
                           direction=AXIS, polarization=X,
                           jones=np.diag([1, spin])/np.sqrt(1+spin**2))
        return np.r_[result["force_N"], result["torque_Nm"], result["absorption_nm2"]*1e-15]

    def norm(y):
        return np.array([np.linalg.norm(y[:3]), np.linalg.norm(y[3:6]), abs(y[6])])

    ref = target(16)
    studies = []
    for order, ratio, nodes in product((12, 16), (1.4, 2.2), (20, 28)):
        a, b, c = (surface(n, order, ratio, nodes) for n in (64, 128, 256))
        studies.append(((4*b-a)/3, (4*c-b)/3))
    y = studies[-1][-1]
    delta = np.max([norm(x-z) for x, z in studies]+[norm(z-y) for _, z in studies]
                   +[norm(ref-target(12))], axis=0)
    errors = norm(y-ref)
    projections = np.array([y[:3]@AXIS, y[3:6]@AXIS, y[6]])
    expected = np.array([ref[:3]@AXIS, ref[3:6]@AXIS, ref[6]])
    robust = (delta <= LIMIT) & (np.minimum(abs(projections), abs(expected)) > LIMIT)
    accepted = (robust & (projections*expected > 0)
                & (errors <= np.minimum([3e-22, 1e-32, 3e-17], .05*abs(expected))))
    if spin == 0:
        accepted[1] = max(errors[1], delta[1]) <= LIMIT[1]
    return dict(radius_nm=radius, wave=wave, d=d, spin=spin, stress=y.tolist(),
                ode=ref.tolist(), shift=delta.tolist(), error=errors.tolist(),
                strict=(np.maximum(delta, errors) <= LIMIT).tolist(),
                original=accepted.tolist())


if __name__ == "__main__":
    for grid in [((142.08,), (532,), (-.001, .001)), ((159,), (505, 594), (-.025,)),
                 ((151,), (491, 603), (-.017, .017))]:
        for case in product(*grid, (1, -1, 0)):
            print(json.dumps(trial(*case), allow_nan=False), flush=True)
