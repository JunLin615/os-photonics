"""Finite versus periodic strip, separating termination and discretization."""
import json
import math
from os_photonics import solve


def distance(a, b):
    return max(abs(complex(*o[key])-complex(*p[key]))
               for o, p in zip(a, b) for key in ("r", "t"))


base = solve(dict(task="examples"))["strips"]
for pol in ("TE", "TM"):
    device = dict(task="grating" if pol == "TE" else "tm", wavelength_nm=base["wavelength_nm"],
                  period_nm=640, fill=.5, thickness_nm=80, ridge_n=base["ridge_n"], groove_n=1)
    periodic = [out["result"] for out in solve([dict(device, harmonics=m, slices=6*m)
                                               for m in (6, 10)])]
    refs = [[o for o in p["orders"] if abs(o["m"]) <= 1] for p in periodic]
    fourier = distance(*refs)
    options = [(1, 1, 10), (2, 1, 10), (3, 1, 10), (3, 1, 16), (3, 2, 10)]
    rows = solve([dict(base, polarization=pol, periods=count, period_cells=16*r,
                       ridge_cells=8*r, depth_cells=2*r, pitch_nm=40/r, padding_cells=5*r,
                       pml_cells=pml*r) for count, r, pml in options])
    tests = [row["result"] for row in rows]
    for test in tests:
        assert test["status"] == "converged"
        assert abs(test["periodic_balance"]) < 1e-10
        assert [v["m"] for v in test["samples"]] == [-1, 0, 1]
        assert math.isclose(sum(test["loss_by_period"])/len(test["loss_by_period"]),
                            test["mean_loss"], abs_tol=1e-12)
    def change(a, b):
        return max(abs(complex(*o[key])-complex(*p[key])) for o, p in zip(
            a["samples"], b["samples"]) for key in ("front", "back"))
    boundary = change(tests[2], tests[3])
    space = [distance(t["samples"], refs[-1]) for t in (tests[2], tests[4])]
    print(json.dumps(dict(strip_array=pol, fourier=fourier, boundary=boundary, space=space,
                          edge=[t["max_change"] for t in tests],
                          absorption=[t["loss_change"] for t in tests],
                          fine_profile=tests[-1]["loss_by_period"])))
    assert boundary < .0002
    assert space[1] < space[0]
    assert tests[2]["max_change"] < .002
    if pol == "TE":
        assert tests[1]["max_change"] < tests[2]["max_change"] < tests[0]["max_change"]
