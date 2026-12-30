"""Reference flats with and without a known absolute level. #7 8234860681."""
from itertools import combinations, permutations
import json
import numpy as np
from scipy.linalg import block_diag
from os_photonics.drift_direction import compare, equal_budget
from probe_repeats import WAVES, corr, predictions


def design(p, held, standards, difference):
    k = len(standards)
    train = WAVES+standards
    waves = train+held+standards
    b = np.column_stack((np.full(len(waves), .05), .12*(np.array(waves)-600)/300))
    expected = np.array([p[w] if w in p else np.full(4, .5) for w in waves]).T
    expected[:, 5:5+k] = .5
    expected[:, -k:] = .5
    shifted = b.copy()
    shifted[:len(train)] = 0.
    cov = block_diag(corr(5, .8), np.eye(k), corr(3, -.6), np.eye(k))*.01**2
    if difference:
        keep = np.delete(np.eye(len(waves)), np.arange(5, 5+k), axis=0)
        keep[-k:, 5:5+k] = -np.eye(k)
        expected = expected@keep.T
        cov = keep@cov@keep.T
        b, shifted = keep@b, keep@shifted
        assert np.all(b[-k:] == 0)
        for sign in (-1., 1.):
            raw = np.zeros(len(waves))
            raw[5:5+k] = raw[-k:] = sign*.005
            assert np.all(keep@raw == 0)
    return dict(predictions=expected, coefficients=b, covariance=cov,
                drift_coefficients=shifted, training=5 if difference else len(train),
                shift=.25, radius=1., tolerance=1e-7)


def study():
    held = (460, 720, 900)
    lookup = {w: v for w, v in zip(WAVES+held, predictions(np.array(WAVES+held)).T)}
    groups = []
    for difference in (False, True):
        for k in (1, 2):
            for standards in combinations(WAVES, k):
                cases = [design(lookup, order, standards, difference) for order in permutations(held)]
                reports = [compare(**case) for case in cases]
                plans = [equal_budget(report=r, shared=.5, radius=1., tolerance=1e-7) for r in reports]
                repeats = None
                if all(p["repeats"] for p in plans):
                    repeats = max(p["repeats"] for p in plans)
                    for case in cases:
                        cov = (.5+.5/repeats)*case["covariance"]
                        assert compare(**dict(case, covariance=cov))["status"] == "separated"
                groups.append(dict(standards=standards, difference=difference, plans=plans,
                                   exposures=(8+2*k)*repeats if repeats else None,
                                   score=min(min(r["training_distance"], r["drift_lower"])
                                             for r in reports)))
    for difference in (False, True):
        feasible = [r for r in groups if r["difference"] == difference and r["exposures"]]
        if feasible:
            best = min(feasible, key=lambda r: (r["exposures"], -r["score"]))
            best["selected"] = True
    return groups


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
