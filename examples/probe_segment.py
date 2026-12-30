"""Independent bounded minimization of Airy separations. #7 8233225159."""
from itertools import combinations, product
import json
import numpy as np
from scipy.optimize import minimize_scalar, lsq_linear
from os_photonics import session
from probe_correlation import airy, reading


def compare(run, n, count, endpoints, bias=None):
    thickness = np.arange(1, n+1)*150
    waves = np.array([400, 460, 510, 565, 720, 810, 900])
    probes = [reading(int(w)) for w in waves]
    index = np.arange(len(waves))
    matrices = [rho**abs(index[:, None]-index) for rho in endpoints]
    values = airy(waves[:, None], thickness)
    fit = dict(reading(600), value=0, split="fit", kind="synthetic",
               specimen="film", instrument="ideal", source="Airy")
    case = dict(task="calibrate", delta_chi2=1e-8,
                candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=int(d))])
                            for d in thickness])

    def plan(ids, held, offsets=bias):
        def spec(m, order):
            return dict(order=[probes[i]["id"] for i in order], matrix=m[np.ix_(order, order)].tolist())

        hold = dict(fit, **reading(520), split="holdout")
        hold["value"] = held
        args = dict(count=count, max_sets=35, correlation=spec(matrices[0], ids),
                    correlation_end=spec(matrices[1], ids[::-1]))
        if offsets is not None:
            args["shared_bias"] = dict(order=[probes[i]["id"] for i in ids[::-1]],
                                       coefficients=[float(offsets[i]) for i in ids[::-1]])
        out = run(dict(case, observations=[fit, hold], probes=[probes[i] for i in ids],
                       probe_plan=args))["result"]
        assert len(out["retained"]) == n
        return out["probe_plan"]

    rows = []
    target = float(airy(520, 300))
    for ids in combinations(index.tolist(), count):
        a, b = [m[np.ix_(ids, ids)] for m in matrices]
        scores, edges = [], []
        for i, j in combinations(range(n), 2):
            z = (values[list(ids), i]-values[list(ids), j])/.01

            def distance(t):
                matrix = (1-t)*a+t*b
                if bias is None:
                    return np.sqrt(z@np.linalg.solve(matrix, z))
                whiten = np.linalg.cholesky(matrix)
                residual = np.linalg.solve(whiten, z)
                column = np.linalg.solve(whiten, bias[list(ids)]/.01)
                fit2 = lsq_linear(column[:, None], -residual, bounds=(-2., 2.), method="bvls")
                assert fit2.success
                return np.linalg.norm(fit2.fun)

            fit1 = minimize_scalar(distance, bounds=(0, 1), method="bounded", options={"xatol": 1e-12})
            assert fit1.success
            edges.append(min(distance(0), distance(1)))
            scores.append(min(edges[-1], fit1.fun))
        result = plan(ids, target)
        error = max(abs(result[key]-min(scores)) for key in ("min_separation", "optimal_upper"))
        assert error <= (1e-8 if bias is None else 1e-7)
        rows.append(dict(ids=ids, score=min(scores), endpoint=min(edges), error=error,
                         limiting=result["limiting"]))
    best = max(r["score"] for r in rows)
    for ids, held in [(list(range(7)), target), (list(reversed(range(7))), 1-target),
                      (list(range(7)), 1-target)]:
        result = plan(ids, held)
        selected = tuple(sorted(ids[i] for i in result["selected"]))
        score = next(r["score"] for r in rows if r["ids"] == selected)
        assert max(abs(score-best), abs(result["min_separation"]-best)) <= (1e-8 if bias is None else 1e-7)
    if bias is not None:
        naive = tuple(plan(list(range(7)), target, None)["selected"])
        naive_score = next(r["score"] for r in rows if r["ids"] == naive)
        return dict(n=n, count=count, endpoints=endpoints, rows=rows, best=best, selected=selected,
                    naive=naive, loss=best-naive_score, bias=bias.tolist())
    edge = max(rows, key=lambda r: r["endpoint"])
    return dict(n=n, count=count, endpoints=endpoints, rows=rows, best=best, selected=selected,
                edge_choice=edge["ids"], loss=best-edge["score"])


if __name__ == "__main__":
    with session() as run:
        for params in product((3, 4), (2, 3), ((-.6, .8), (0., .8), (-.85, .65))):
            print(json.dumps(compare(run, *params), allow_nan=False))
