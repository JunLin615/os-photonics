"""Test when cascading guided power waves loses near-field information."""
from cmath import exp
import json
from math import asin, pi

from os_photonics import solve


def error(a, b):
    return max(abs(complex(*x)-complex(*y))
               for row, other in zip(a, b) for x, y in zip(row, other))


def experiment(clad, defect=True):
    p = [1]*clad + [2, 2] + [1]*clad
    q = p.copy()
    if defect:
        q[clad+2] = 2.3
    unit = [p, q, p]
    guide = dict(wavelength_nm=1000, spacing_nm=100, dz_nm=50,
                 index_grid=unit, polarization="TE")
    gaps = [0, 1, 4, 12, 24]
    extract = dict(guide, task="guide2ds")
    first, *pairs = [r["result"] for r in solve([extract]+[
        dict(extract, index_grid=unit+[p]*gap+[q, p]) for gap in gaps])]
    assert first["channels"] == ["left_TE0", "right_TE0"]
    theta = 2*asin(pi*first["basis"][0]["n_eff"]*guide["dz_nm"]/guide["wavelength_nm"])

    def component(names, start):
        return dict(source=first["source"], channels=names, S=first["S"],
                    reference_planes_nm=[start, start+100])

    def cascade(gap):
        # The two reference rows coincide for zero gap.
        phase = exp(1j*theta*gap)
        return dict(task="circuit", wavelength_nm=1000,
                    components=[component(["L", "a"], 0), component(["b", "R"], 100+50*gap)],
                    links=[dict(source="discrete uniform guide", channels=["a", "b"],
                                through=[phase.real, phase.imag])])

    box = solve(dict(guide, task="guidebox", gap_steps=gaps))["result"]
    radiation = [item["max_complex_error"] for item in box["pairs"]]
    if clad == 4:
        assert box["pairs"][-1]["complex_errors"][2][0] < 1e-5
    if clad == 3 and defect:
        assert radiation[1] > 0.9
    circuits = [r["result"] for r in solve([cascade(gap) for gap in gaps])]
    changes = [error(a["S"], b["S"]) for a, b in zip(circuits, pairs)]
    assert all(c["feedback_residual"] < 1e-10 for c in circuits)
    print(json.dumps(dict(clad=clad, defect=defect, gaps=gaps, guided_errors=changes,
                          all_propagating_errors=radiation,
                          unit_omitted=first["columns"][0]["omitted"],
                          pair_omitted=[p["columns"][0]["omitted"] for p in pairs])))
    return changes


assert max(experiment(3, False)) < 1e-11
narrow = experiment(2)
assert narrow[0] > 0.03 and narrow[-1] < 4e-5
threshold = experiment(3)
assert threshold[1] > 0.9
wide = experiment(4)
assert wide[-1] > 0.02
