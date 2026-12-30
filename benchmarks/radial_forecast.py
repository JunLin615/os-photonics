"""Synthetic amplitude and flux transfer. #1110 comment 8231912461."""
from itertools import product
import json
import numpy as np

from os_photonics.graded_increment import KEYS, assess
from os_photonics.radial_forecast import predict
from os_photonics.utilities import guide
from radial_reference import reference


def trial(q):
    budget = guide("graded_increment")["example"]
    limits = {k: budget[k] for k in ("resolution", "caps", "relative")}
    for row in predict(**q)["rows"]:
        target, amplitudes = [], []
        for level in row["levels"]:
            ref = reference(q["wavelength_nm"], q["radius_nm"], row["d"],
                            counter=complex(*q["counter"]), order=level["order"],
                            angles_deg=q["angles_deg"], mean=complex(*q["mean_index"]))
            p = ref["absorption"]*1e-15
            torque = q["spin"]*p*q["wavelength_nm"]/(2*np.pi*299792458e9)
            target.append([ref["force"], torque, p, 0.])
            amplitudes.append(ref["amplitude"])

        def pair(key):
            return np.asarray([item[key] for item in row["levels"]])

        terms = pair("terms").transpose(1, 0, 2)
        direct = assess(pair("values"), target, components=terms, **limits)
        reconstructed = assess(pair("from_field"), target, **limits)
        fields = pair("amplitude")@np.array([1, 1j])
        err = fields[1]-amplitudes[1]
        shift = max(np.max(abs(a-b)) for a, b in (fields, amplitudes))
        angular = bool(shift <= 1e-7 and np.max(abs(err)) <= 1e-4)
        closure = abs(pair("closure")[:, 1:3])
        closed = bool(np.all(closure <= [1e-32, 3e-17]))
        yield dict(query=q, prediction=row, keys=KEYS, target=target, direct=direct,
                   reconstructed=reconstructed, angle_shift=shift, angular=angular, closed=closed,
                   angle_error=np.stack((err.real, err.imag), axis=-1).tolist())


def cases():
    case = guide("radial_forecast")["example"]
    for mean, radius, wave, (spin, counter) in product(
            ([1.5, .01], [1.61, .025]), (121, 163), (486, 612), ((1, [0, 1]), (-1, [.4, -.7]))):
        query = dict(case, radius_nm=radius, wavelength_nm=wave, mean_index=mean,
                     counter=counter, spin=spin, gradients=[-.009, .009, -.035, .035, -.08, .08])
        yield query


if __name__ == "__main__":
    for query in cases():
        for result in trial(query):
            print(json.dumps(result, allow_nan=False), flush=True)
