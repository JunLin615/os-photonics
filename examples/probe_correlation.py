"""Independent Airy and covariance checks. #7 comment 8232211024."""
from itertools import combinations, product
import json

import numpy as np
from os_photonics import session


def reading(wave):
    return dict(quantity="R", sigma=.01, id=f"p{wave}", samples=[
        dict(wavelength_nm=wave, angle_deg=0, polarization="s", weight=1)])


def airy(wave, thickness):
    # n=2 film in air, normal incidence.
    x = 9/16*np.sin(4*np.pi*thickness/wave)**2
    return x/(1+x)


def compare(run, n, count, rho):
    thickness = np.arange(1, n+1)*150
    waves = np.array([400, 460, 510, 565, 720, 810, 900])
    probes = [reading(int(w)) for w in waves]
    index = np.arange(len(waves))
    corr = rho**abs(index[:, None]-index)
    model = dict(order=[p["id"] for p in probes], matrix=corr.tolist())
    fit = dict(reading(600), value=0, split="fit", kind="synthetic",
               specimen="film", instrument="ideal", source="Airy")
    case = dict(task="calibrate", delta_chi2=1e-8,
                candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=int(d))])
                            for d in thickness])

    def plan(order, value, correlation):
        held = dict(fit, **reading(520), split="holdout")
        held["value"] = value
        result = run(dict(case, observations=[fit, held], probes=order,
                          probe_plan=dict(count=count, max_sets=35,
                                          correlation=correlation)))["result"]
        assert len(result["retained"]) == n
        return result["probe_plan"]

    values = airy(waves[:, None], thickness)
    def minimum(selection):
        matrix = corr[np.ix_(selection, selection)]
        rows = values[list(selection)]
        distances = []
        for i, j in combinations(range(n), 2):
            y = (rows[:, i]-rows[:, j])/.01
            distances.append(np.sqrt(y@np.linalg.solve(matrix, y)))
        return min(distances)

    scores = [(s, minimum(s)) for s in combinations(range(len(waves)), count)]
    best = max(score for _, score in scores)
    held = float(airy(520, 300))
    for selection, expected in scores:
        subset = [probes[i] for i in selection]
        covariance = dict(order=[p["id"] for p in subset],
                          matrix=corr[np.ix_(selection, selection)].tolist())
        observed = plan(subset, held, covariance)
        assert abs(expected-observed["min_separation"]) <= 1e-9
    original = plan(probes, held, model)
    reverse = plan(probes[::-1], held, model)
    changed = plan(probes, 1-held, model)
    for test, flip in ((original, False), (reverse, True), (changed, False)):
        ids = [len(waves)-1-i if flip else i for i in test["selected"]]
        assert test["evaluated"] == len(scores)
        assert max(abs(test["min_separation"]-best), abs(minimum(ids)-best)) <= 1e-9
    independent = plan(probes, held, None)
    return dict(n=n, count=count, rho=rho, waves_nm=waves.tolist(), nominal=original,
                independent=independent, evaluated=scores, best=best,
                loss=best-minimum(independent["selected"]))


if __name__ == "__main__":
    with session() as run:
        for params in product((3, 4), (2, 3), (0., .8, -.6)):
            print(json.dumps(compare(run, *params), allow_nan=False))
