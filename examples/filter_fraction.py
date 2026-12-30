"""Published NBS Table 2 with hypothetical budgets. See docs/paired.md, #7 8235071522."""
from itertools import product
import json
import numpy as np
from scipy.optimize import linprog
from os_photonics.paired_fraction import solve


def audit(request, hold):
    # Separate Charnes-Cooper LP normalized at each prediction endpoint.
    def lp(rows, t, sign):
        matrix = []
        for row in rows:
            for direction in (-1, 1):
                x = row["A"]-direction*row["error_A"]
                y = row["B"]+direction*row["error_B"]
                matrix.append(direction*np.array([1-x, x, -x*y, -(1-x)*y]))
        for i, j, key in ((0, 3, "black"), (1, 2, "clear"), (2, 3, "ratio")):
            for mult, value in zip((-1, 1), request[key]):
                v = np.zeros(4)
                v[i], v[j] = mult, -mult*value
                matrix.append(v)
        out = linprog(sign*np.array([1-t, t, 0., 0.]), A_ub=matrix, b_ub=np.zeros(len(matrix)),
                      A_eq=[[0., 0., t, 1-t]], b_eq=[1.], method="highs",
                      options={"primal_feasibility_tolerance": 1e-10})
        assert out.success or out.status == 2
        return sign*out.fun if out.success else None

    r = solve(**request)
    rows = request["rows"]
    train = [x for x in rows if x["split"] == "fit"]
    test = rows[hold]
    prediction = [lp(train, test["A"]-s*test["error_A"], s) for s in (1, -1)]
    joint = lp(rows, 0., 1) is not None
    assert joint == (r["status"] == "compatible")
    if r["status"] == "training_excluded":
        assert prediction == [None, None]
    else:
        np.testing.assert_allclose(prediction, r["prediction"], atol=1e-9, rtol=0)
    return r


if __name__ == "__main__":
    pairs = [(.10399, .10303), (.31362, .31211), (.58981, .58588)]
    for width, error, hold in product((0, .05), (0, .000005, .0005), (2, 0, 1)):
        req = dict(source="https://doi.org/10.6028/jres.076A.040 Table 2", kind="published",
                   budget_source="hypothetical sensitivity", black=[0, width], clear=[1-width, 1],
                   ratio=[.5, 2], rows=[dict(A=x, B=y, error_A=error, error_B=error,
                                            split="holdout" if i == hold else "fit")
                                        for i, (x, y) in enumerate(pairs)])
        print(json.dumps(dict(request=req, result=audit(req, hold)), allow_nan=False))
