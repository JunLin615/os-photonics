"""Signed radial response corrections on matched sites. #1110 comment 8231825434."""
import json
import sys
from functools import lru_cache

import numpy as np
from os_photonics.graded_increment import assess
from os_photonics.spherical_layers import standing


@lru_cache(256)
def layered(wave, radius, n, order, d):
    g = np.r_[0., (np.arange(n)+.5)/n]-17/32
    out = standing(wavelength_nm=wave, radii_nm=radius*np.linspace(.5, 1, n+1),
                   indices=1.5+.01j+d*g, order=order, nodes=2*order, angles_deg=[],
                   counter=1j, spin=1, irradiance_W_m2=1000)
    return np.array([out[k] for k in ("axial_N", "torque_Nm", "net_W")]+[0.])


def trial(record, extrapolate=False):
    q, probe = record["query"], record["probe"]["result"]
    budgets = {k: q[k] for k in ("resolution", "caps", "relative")}
    raw = np.array(probe["uniform"])
    for row in record["result"]["rows"]:
        d = row["d"]
        direct = np.array(row["direct"]["values"])
        estimates = []
        for i, (n, order, h) in enumerate(((64, 12, .0005), (128, 16, .00025))):
            def sphere(v):
                def solve(layers):
                    return layered(q["wavelength_nm"], q["radius_nm"], layers, order, v)
                return (4*solve(2*n)-solve(n))/3

            def voxel(v):
                src = record["wide"]["result"] if abs(v) >= .001 else probe
                y, = [r for r in src["rows"] if r["d"] == v]
                return np.array(y["direct"]["values"][i])

            def changes(a, b, c):
                return np.array([b, (c-a)*(d/(2*h)), ((a-b)+(c-b))*(.5*(d/h)**2)])

            def expand(fn, base):
                if not extrapolate:
                    return changes(fn(-h), base, fn(h))
                from os_photonics.symmetric_response import terms
                step = (.001, .00025)[i]
                return terms(value=base, inner=[fn(-step), fn(step)],
                             outer=[fn(-2*step), fn(2*step)], step=step, offset=d)

            radial = expand(sphere, sphere(0.))
            lattice = expand(voxel, raw[i])
            lattice[:, 3] = 0.
            estimates.append([radial, lattice])

        radial, lattice = np.array(estimates).transpose(1, 0, 2, 3)
        scores = {}
        for degree in (1, 2):
            count = degree+1
            approx = radial[:, :count].sum(axis=1)
            remainder = direct-lattice[:, :count].sum(axis=1)
            a, b = (x[:, :count].transpose(1, 0, 2) for x in (radial, lattice))
            scores[f"radial_{degree}"] = assess(approx, row["target"], components=a, **budgets)
            scores[f"remainder_{degree}"] = assess(
                approx+remainder, row["target"], components=[*a, *b, raw, direct, remainder,
                                                            approx], **budgets)
        yield dict(group=record["group"], cells=q["diameter_cells"], wave=q["wavelength_nm"],
                   radius_nm=q["radius_nm"], d=d, target=row["target"], original=row["increment"],
                   radial_terms=radial.tolist(), voxel_terms=lattice.tolist(), scores=scores)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--extrapolate"]):
        sys.exit("expected optional --extrapolate")
    for line in sys.stdin:
        for row in trial(json.loads(line), bool(sys.argv[1:])):
            print(json.dumps(row, allow_nan=False), flush=True)
