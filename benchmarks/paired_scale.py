"""Matched reference and sample efficiency. #7 8237151690."""
import json
import numpy as np
from scipy.optimize import linprog
from ramp_standards import exposures
from os_photonics.paired_scale import project, signal_box


def independent(samples, reference, n):
    # Variables N0/N, N0/(N*g), p, q. Keep every row separately.
    rows = [[1, -1.14, 0, 0, 0], [-1, .86, 0, 0, 0]]
    for i, box in enumerate([reference]+samples):
        (a, b), (c, d) = [[float(t/n) for t in pair] for pair in box]
        j, k = int(i > 0), int(i == 0)
        rows.extend([[0, a, -j, -k, 0], [0, -b, j, k, 0],
                     [c, 0, j, k, 1], [-d, 0, -j, -k, -1]])
    data = np.array(rows)
    for sign in (1, -1):
        out = linprog([0, 0, sign, 0], data[:, :4], data[:, 4],
                      bounds=[(0, None)]*2+[(0, 1), (.498, .502)],
                      options=dict(primal_feasibility_tolerance=1e-10))
        if not out.success:
            raise ArithmeticError(out.message)
        yield sign*out.fun


def study():
    for n, sign, i, args, refs in exposures():
        def box(row):
            return signal_box(ports=row["ports"], dark=row["dark"], risk=args["risk"]/6)

        bounds, changes = [], []
        for state, ref in zip(args["states"], refs):
            sample = [box(row) for row in state["cells"][0].values()]
            result = project(samples=sample, reference=box(ref), reference_share=[.498, .502],
                             gain=[.86, 1.14])
            direct = list(independent(sample, box(ref), n))
            changes.extend(abs(float(x)-y) for x, y in zip(result, direct))
            bounds.append(result)
        lo, hi = [.002*float(u+v-1) for u, v in zip(*bounds)]
        yield dict(n=n, sign=sign, i=i, difference_W=[lo, hi], covered=lo <= 2e-6 <= hi,
                   positive=lo > 0, gap=max(changes), agree=max(changes) <= 1e-9)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
