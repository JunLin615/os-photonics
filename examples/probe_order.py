"""Sequence dependence of the infinite repetition floor. #7 8234828780."""
from itertools import permutations
import json
import numpy as np
from scipy.linalg import block_diag
from os_photonics.drift_direction import compare, equal_budget, repeated
from probe_repeats import WAVES, corr, predictions


def study():
    held = (460, 720, 900)
    p = predictions(np.array(WAVES+held))
    lookup = {w: column for w, column in zip(WAVES+held, p.T)}
    budget = dict(radius=1., tolerance=1e-7)

    def evaluate(train, sequence):
        n = len(train)
        waves = np.array(train+sequence)
        c = block_diag(corr(n, .8), corr(3, -.6))*.01**2
        args = dict(predictions=np.array([lookup[w] for w in waves]).T, training=n,
                    coefficients=np.column_stack((np.full(n+3, .05), .12*(waves-600)/300)),
                    shift=.25, **budget)
        report = compare(covariance=c, **args)
        plan = equal_budget(report=report, shared=.5, **budget)
        checks = {}
        if plan["status"] == "overlap_at_limit":
            checks["limit"] = compare(covariance=.5*c, **args)["status"]
            assert checks["limit"] == "overlap"
        if plan["repeats"]:
            for r in (plan["repeats"], plan["repeats"]-1):
                if r:
                    cov = repeated(covariance=c, training=n, repeats=[r]*2, shared=[.5]*2)
                    checks[r] = compare(covariance=cov, **args)["status"]
            assert checks[plan["repeats"]] == "separated"
            if plan["status"] == "minimum" and plan["repeats"] > 1:
                assert checks[plan["repeats"]-1] == "overlap"
        frozen = None
        if train in ((400, 510, 810), WAVES):
            rho = 0. if n == 3 else .2
            cov = repeated(covariance=c, training=n, repeats=[4, 2], shared=[rho]*2)
            frozen = compare(covariance=cov, **args)["status"]
        return dict(train=train, held=sequence, plan=plan, checks=checks, frozen=frozen,
                    distance=min(report["training_distance"], report["drift_lower"]),
                    upper=min(report["training_distance"], report["drift_upper"]))

    for n in (3, 5):
        original = [evaluate(t, held) for t in permutations(WAVES, n)]
        chosen = max(original, key=lambda x: x["distance"])["train"]
        for row in original:
            yield dict(row, selected=row["train"] == chosen)
        for seq in list(permutations(held))[1:]:
            for t in permutations(WAVES, n):
                yield dict(evaluate(t, seq), selected=t == chosen)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
