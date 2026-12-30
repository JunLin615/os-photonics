"""Fixed-phase independent feasibility via a three-variable linear program."""
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from os_photonics.jones_affine import _groups

rng = np.random.default_rng(5295)
counts = [0, 0]
for x, y in [(1, 0), (-1, 0), (0, 1), (0, -1),
             (Fraction(3, 5), Fraction(4, 5)), (Fraction(-4, 5), Fraction(3, 5))]:
    matrix = np.array([[1, 1, 0], [1, 0, 1], [1, -1, 0], [1, 0, -1],
                       [1, x, y], [1, -y, x], [1, -x, -y]], float)
    for i in range(8):
        values = matrix@rng.normal(size=3)+rng.uniform(-.002, .002, 7)
        if i % 2:
            values[5] += .2
        row = dict(quantity="net_W", values=values[:4].tolist(), errors=[.003]*4,
                   observations=[[k, float(values[4+k]), .003] for k in range(3)])
        feasible = all(any(a*(1+x)+b*y+c*(1-x) <= 0 for a,b,c in group)
                       for group in _groups(row))
        lp = linprog(np.zeros(3), A_ub=np.vstack([matrix, -matrix]),
                     b_ub=np.r_[values, -values]+.003, bounds=(None, None))
        assert lp.status in (0, 2) and feasible == lp.success
        counts[int(feasible)] += 1
assert counts == [24, 24]

# The same LP check with two arbitrary finite gates and a zero mean.
counts = [0, 0]
for x, y in [(1, 0), (-1, 0), (Fraction(3, 5), Fraction(4, 5))]:
    gates = [[.75, .25], [-.25, .5], [0, 0]]
    matrix = np.array([[1, 1, 0], [1, 0, 1], [1, -1, 0], [1, 0, -1]]
                      +[[1, a*x-b*y, b*x+a*y] for a, b in gates], float)
    for i in range(8):
        values = matrix@rng.normal(size=3)+rng.uniform(-.002, .002, 7)
        if i % 2:
            values[5] += .2
        row = dict(quantity="net_W", values=values[:4].tolist(), errors=[.003]*4,
                   observations=[[gate, float(values[4+k]), .003] for k, gate in enumerate(gates)])
        feasible = all(any(a*(1+x)+b*y+c*(1-x) <= 0 for a,b,c in group)
                       for group in _groups(row))
        lp = linprog(np.zeros(3), A_ub=np.vstack([matrix, -matrix]),
                     b_ub=np.r_[values, -values]+.003, bounds=(None, None))
        assert lp.status in (0, 2) and feasible == lp.success
        counts[int(feasible)] += 1
assert counts == [12, 12]
