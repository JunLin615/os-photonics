"""Test ambiguity witnesses against spin transfer. #1110 comment 8236226837."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.green_jones import spin_budget
from os_photonics.jones_probe import _functional
from jones_axial_flux import GAIN, N, profile, nested_basis, nested_weights, illuminate, SHIFT


def states():
    for s in (1, -1):
        for a, b in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 1j), (1, -1j)]:
            v = np.kron([a, b], [1, 1j*s])/np.hypot(abs(a), abs(b))
            yield s, v


def reference(r, w):
    saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                         harmonics={j: profile(j, 1) for j in GAIN}, order=15, radial=28, polar=26)
    channels = nested_weights(expansion=saved, weights=GAIN)
    refs = []
    for s, v in states():
        out = illuminate(channels=channels, degree=2, forward=v[:2], reverse=v[2:])
        refs.append(float((s-out["m"])@out["power_W"]))
    return refs


def trial(row, wavelength, refs):
    for i, (spin, v) in enumerate(states()):
        weights = _functional(v)
        readings = {}
        for k in ("torque_Nm", "net_W", "other_W"):
            signals = row["responses"][k]["signal"]
            readings[k] = float(sum(c*Fraction(signals[j]) for j, c in weights.items())/2)
        check = spin_budget(**readings, spin=spin, wavelength_nm=wavelength, order=15,
                            symmetry=3, errors=SHIFT[1:])
        if row["factor"] == 1:
            check["modal_W"] = refs[i]
            check["modal_error_W"] = abs(check["residual_W"]-refs[i])
        yield dict(radius_nm=row["radius_nm"], wavelength_nm=wavelength, state=i, spin=spin,
                   factor=row["factor"], fixed=row["fixed"], scale=row["scale"], **readings, **check)


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        r = item["radius_nm"]
        w = {142.08: 532, 161: 488}[r]
        if r not in cache:
            cache[r] = reference(r, w)
        for record in trial(item, w, cache[r]):
            print(json.dumps(record, allow_nan=False))
