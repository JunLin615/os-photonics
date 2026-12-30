"""Compare a frozen layer study to the continuum and cell averages."""
import json
import sys
import numpy as np
from os_photonics.guided_layers import redistribute_depth
from guided_layers import layered, F0
from guided_inertia import errors, continuum
from guided_modes import exact
from guided_thermal_split import temperature, averages


def check(case):
    solid = layered(case["n"], case["kind"])["structure"]
    z = np.array(solid["nodes_m"])[solid["tetrahedra"], 2]
    kernel = np.asarray(case["kernel"])
    assert [r["hz"] for r in case["rows"]] == [r*F0 for r in (.9, .97, 1, 1.03, 1.1)]
    for row in case["rows"]:
        hz = row["hz"]
        raw = errors([complex(*p) for p in row["total"]], continuum(hz))
        ref = exact(hz)[1][0]
        a = kernel @ averages(z, hz, 24)
        b = kernel @ temperature(z, hz).mean(axis=1)
        c = complex(*row["numerator"])
        yield raw+[abs(x/ref) for x in (a-ref, b-a, c-b)]


def control():
    nodes = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 2]]
    for depths, tip in (([0, 1, 2], 4), ([0, 2, 2], 3), ([0, 1, 3], 3)):
        try:
            redistribute_depth(nodes_m=nodes, tetrahedra=[[0, 1, 2, tip]], depths_m=depths)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid mapping accepted")


if __name__ == "__main__":
    control()
    for case in json.load(sys.stdin):
        values = np.asarray(list(check(case)))
        passes = values <= .05
        print(case["n"], case["kind"], passes.sum(axis=0), passes.all(axis=1).sum(),
              values.max(axis=0))
