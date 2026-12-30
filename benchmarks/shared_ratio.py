"""Same scale ratio in both colors versus a joint LP. #7 8237241665."""
from fractions import Fraction as F
import json
import numpy as np
from scipy.optimize import linprog
from scale_drift import inequalities, exposures, signal_box
from os_photonics.paired_scale import common


def joint(groups, n):
    rows = []
    eq = np.zeros((2, 13))
    cost = np.zeros(13)
    for i, color in enumerate(groups):
        data = inequalities(color["samples"], color["reference"], n, .005)
        block = np.zeros((len(data), 14))
        block[:, 6*i:6*i+6] = data[:, :6]
        block[:, -1] = data[:, -1]
        rows.extend(block)
        eq[i, 6*i+4:6*i+6] = 1
        eq[i, -1] = -1
        cost[6*i+2:6*i+4] = .5
    data = np.array(rows)
    for sign in (1, -1):
        fit = linprog(sign*cost, data[:, :-1], data[:, -1], eq, [0, 0],
                      options=dict(primal_feasibility_tolerance=1e-10,
                                   dual_feasibility_tolerance=1e-10))
        if not fit.success:
            raise ArithmeticError(fit.message)
        yield .002*(sign*fit.fun-1)


def study():
    for n, sign, i, args, refs in exposures():
        if n < 10**10 and i >= 4:
            continue

        def box(row):
            return signal_box(ports=row["ports"], dark=row["dark"], risk=args["risk"]/6)

        groups = [dict(samples=[box(x) for x in state["cells"][0].values()], reference=box(ref),
                       reference_share=[F(".498"), F(".502")], gain=[F(".86"), F("1.14")])
                  for state, ref in zip(args["states"], refs)]
        a, b = list(joint(groups, n))
        previous = None
        for panels in (1, 8, 32):
            left, right = common(colors=groups, reference_scale=[".995", "1.005"], panels=panels)
            if previous:
                assert previous[0] <= left <= right <= previous[1]
            previous = left, right
            lo, hi = [.002*float(x-1) for x in (left, right)]
            assert lo <= a+1e-12 and b <= hi+1e-12
            yield dict(n=n, sign=sign, i=i, panels=panels, difference_W=[lo, hi],
                       lp_W=[a, b], extra_W=hi-lo-(b-a), covered=lo <= 2e-6 <= hi,
                       lp_covered=a <= 2e-6 <= b, positive=lo > 0, lp_positive=a > 0)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
