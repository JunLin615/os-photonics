"""Independent circular channels vs two-surface stress. #1110 comment 8232570094."""
import json
from itertools import product
import numpy as np

from os_photonics.vacuum_stress import integrate
from layer_stress import terms, AXIS, X, LIMIT
from radial_reference import reference


def trial(radius, wave, d, label):
    x, y = dict(y=(0, 1), minus_y=(0, -1), circular=(1/np.sqrt(2), 1j/np.sqrt(2)),
                x=(1, 0))[label]

    def target(order):
        values = np.zeros(3)
        for s in (1, -1):
            ratio = 1j*(x-1j*s*y)
            ref = reference(wave, radius, d, counter=ratio, order=order)
            power = ref["absorption"]*1e-15
            values += np.array([ref["force"], s*power*wave/(2*np.pi*299792458e9), power])/2
        return values

    def surface(n, order, ratio, nodes):
        result = integrate(source="synthetic", terms=terms(radius, wave, d, n, order),
                           wavelength_nm=wave, irradiance_W_m2=1000, object_nm=radius,
                           surface_nm=ratio*radius, nodes=nodes, counter=[0, 1],
                           direction=AXIS, polarization=X,
                           counter_jones=[[x.real, x.imag], [y.real, y.imag]])
        return np.r_[result["force_N"], result["torque_Nm"], result["absorption_nm2"]*1e-15]

    def norm(v):
        return np.array([np.linalg.norm(v[:3]), np.linalg.norm(v[3:6]), abs(v[6])])

    ref = target(16)
    studies = []
    for order, ratio, nodes in product((12, 16), (1.4, 2.2), (20, 28)):
        a, b, c = [surface(n, order, ratio, nodes) for n in (64, 128, 256)]
        studies.append(((4*b-a)/3, (4*c-b)/3))
    final = studies[-1][1]
    shift = np.max([norm(a-b) for a,b in studies]+[norm(b-final) for _,b in studies]
                   +[abs(ref-target(12))], axis=0)
    error = norm(final-np.r_[ref[0]*AXIS, ref[1]*AXIS, ref[2]])
    projected = np.array([final[:3]@AXIS, final[3:6]@AXIS, final[6]])
    zero = np.array([label in ("y", "minus_y"), label == "x", False])
    passed = ((shift <= LIMIT) & (np.minimum(abs(projected), abs(ref)) > LIMIT)
              & (ref*projected > 0)
              & (error <= np.minimum([3e-22, 1e-32, 3e-17], .05*abs(ref))))
    passed[zero] = ((shift <= LIMIT) & (error <= LIMIT) & (abs(ref) <= LIMIT)
                    & (abs(projected) <= LIMIT))[zero]
    return dict(radius_nm=radius, wave=wave, d=d, polarization=label, stress=final.tolist(),
                reference=ref.tolist(), shift=shift.tolist(), error=error.tolist(),
                symmetric_zero=zero.tolist(), passed=passed.tolist())


if __name__ == "__main__":
    for grid in [((142.08,), (532,), (-.001, .001)), ((151,), (491, 603), (-.017, .017))]:
        for values in product(*grid, ("y", "minus_y", "circular", "x")):
            print(json.dumps(trial(*values), allow_nan=False), flush=True)
