"""Monotone ramp increments. #1110 comment 8230768436."""
import json
from itertools import product
import sys
import numpy as np
from os_photonics.graded_increment import compare, KEYS
from finite_increment import SHIFT, CAP
from radial_reference import reference


def request(group, n, radius, wave):
    axis, transverse, gradients = [
        ([-1, 2, 2], [2, 1, 0], [-.006, .006, -.025, .025]),
        ([3, -1, 2], [1, 3, 0], [-.015, .015]),
        ([1, 1, 1], [1, -1, 0], [-.004, .004, -.012, .012])][group]

    def target(d, l):
        ref = reference(wave, radius, d, order=l)
        power = ref["absorption"]*1e-15
        return [ref["force"], power/(2*np.pi*299792458e9/wave), power, 0.]

    return dict(radius_nm=radius, wavelength_nm=wave, diameter_cells=n, axis=axis,
                transverse=transverse, gradients=gradients, sampling="matched",
                targets=[[target(d, l) for l in (12, 16)] for d in gradients],
                resolution=dict(zip(KEYS, SHIFT)), caps=dict(zip(KEYS, CAP)), relative=.05)


if __name__ == "__main__":
    for i, grid in enumerate([((6, 8), (127, 159), (505, 594)), ((7,), (136, 153), (473, 578)),
                              ((6, 7, 8), (142.08,), (532,))]):
        for args in product(*grid):
            query = request(i, *args)
            if sys.argv[1:] == ["--example"]:
                print(json.dumps(query, allow_nan=False))
                sys.exit()
            print(json.dumps(dict(group=i, query=query, result=compare(**query)),
                             allow_nan=False), flush=True)
