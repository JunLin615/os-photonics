"""Independent sample shares and reference-scale drift. #7 8237181849."""
import json
import numpy as np
from scipy.optimize import linprog
from ramp_standards import exposures
from os_photonics.paired_scale import average, signal_box


def inequalities(samples, reference, n, radius):
    # x=N0/N, y=N0/(N*g), p1, p2, reference plus and minus shares times scale.
    rows = [[1, -1.14, 0, 0, 0, 0, 0], [-1, .86, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 1, 1, 1+radius], [0, 0, 0, 0, -1, -1, radius-1],
            [0, 0, 0, 0, .498, -.502, 0], [0, 0, 0, 0, -.502, .498, 0]]
    (a, b), (c, d) = [[float(t/n) for t in pair] for pair in reference]
    rows.extend([[0, a, 0, 0, -1, 0, 0], [0, -b, 0, 0, 1, 0, 0],
                 [c, 0, 0, 0, 0, -1, 0], [-d, 0, 0, 0, 0, 1, 0]])
    for i, box in enumerate(samples):
        (a, b), (c, d) = [[float(t/n) for t in pair] for pair in box]
        j, k = 1-i, i
        rows.extend([[0, a, -j, -k, 0, 0, 0], [0, -b, j, k, 0, 0, 0],
                     [c, 0, j, k, 0, 0, 1], [-d, 0, -j, -k, 0, 0, -1]])
    return np.array(rows)


def check(samples, reference, n, radius):
    data = inequalities(samples, reference, n, radius)
    for sign in (1, -1):
        fit = linprog([0, 0, sign, sign, 0, 0], data[:, :6], data[:, 6],
                      options=dict(primal_feasibility_tolerance=1e-10))
        if not fit.success:
            raise ArithmeticError(fit.message)
        yield sign*fit.fun/2


def study():
    for n, sign, i, args, refs in exposures():
        def box(row):
            return signal_box(ports=row["ports"], dark=row["dark"], risk=args["risk"]/6)

        groups = [([box(x) for x in state["cells"][0].values()], box(ref))
                  for state, ref in zip(args["states"], refs)]
        for radius in (0., .0005, .001, .002, .005):
            bounds, gaps = [], []
            for samples, reference in groups:
                result = average(samples=samples, reference=reference, reference_share=[.498, .502],
                                 gain=[.86, 1.14], reference_scale=[1-radius, 1+radius])
                direct = check(samples, reference, n, radius)
                gaps.extend(abs(float(x)-y) for x, y in zip(result, direct))
                bounds.append(result)
            lo, hi = [.002*float(x+y-1) for x, y in zip(*bounds)]
            yield dict(n=n, sign=sign, i=i, radius=radius, difference_W=[lo, hi],
                       covered=lo <= 2e-6 <= hi, positive=lo > 0, gap=max(gaps),
                       agree=max(gaps) <= 1e-9)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
