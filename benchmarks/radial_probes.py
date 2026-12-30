"""Prepare extra synthetic probe and holdout solves for #1110 comment 8231825434."""
import json
import sys
from os_photonics.graded_increment import compare
from radial_reference import reference
import numpy as np


def targets(q, d, order):
    wave = q["wavelength_nm"]
    row = reference(wave, q["radius_nm"], d, order=order)
    power = row["absorption"]*1e-15
    return [row["force"], power*wave/(2*np.pi*299792458e9), power, 0.]


def run(q, gradients):
    q = dict(q, gradients=gradients, targets=[[targets(q, d, l) for l in (12, 16)]
                                             for d in gradients])
    return dict(query=q, result=compare(**q))


if __name__ == "__main__":
    records = list(map(json.loads, sys.stdin))
    for wave in (499, 621):
        q = dict(records[0]["query"], wavelength_nm=wave, radius_nm=147, diameter_cells=7,
                 axis=[2, -3, 1], transverse=[3, 2, 0])
        records.append(dict(group=3, **run(q, [-.03, .03])))
    for record in records:
        record["probe"] = run(record["query"], [-.0005, .0005, -.00025, .00025])
        print(json.dumps(record, allow_nan=False), flush=True)
