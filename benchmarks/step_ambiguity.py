"""Continuous step ambiguity against discrete minimax fitting. #7 8236683852."""
from itertools import product
import json
import numpy as np
from scipy.optimize import linprog
from os_photonics.step_ambiguity import contrast


def study():
    for tau, factor in product((.5, 5, 50, 1.7), (1.11, 1.12)):
        row = contrast(tau_s=tau*1e-9, alternative_s=tau*factor*1e-9, amplitude_K=1e-7)
        time = np.linspace(0, 40*tau, 10001)
        y = np.exp(-time/tau)
        X = np.column_stack((np.ones_like(time), np.exp(-time/(tau*factor))))
        A = np.vstack((X, -X))
        result = linprog([0, 0, 1], np.column_stack((A, -np.ones(len(A)))),
                         np.r_[y, -y], bounds=(None, None),
                         options=dict(primal_feasibility_tolerance=1e-10,
                                      dual_feasibility_tolerance=1e-10))
        if not result.success:
            raise ArithmeticError(result.message)
        gap = abs(result.fun-2*row["shared_halfwidth_K"]/1e-7)
        yield dict(tau_ns=tau, factor=factor, disjoint=.95*factor > 1.05,
                   normalized_gap=gap, agree=gap <= 1e-7,
                   shared=[row["shared_halfwidth_K"] <= e for e in (1e-12, 1e-9)], **row)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
