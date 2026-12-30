"""Equal-total-intensity tomography of one Hermitian Jones response."""
from fractions import Fraction
from itertools import combinations
from math import isfinite, nextafter


def states(*, squared_norm):
    """Rows x+, y+, x−, y−, then each pair in phase and in quadrature."""
    import numpy as np
    if not 0 < squared_norm < np.inf:
        raise ValueError("expected positive finite squared norm")
    basis = np.eye(4)
    pairs = [(basis[i]+phase*basis[j])*np.sqrt(squared_norm/2)
             for i, j in combinations(range(4), 2) for phase in (1, 1j)]
    return np.vstack([basis*np.sqrt(squared_norm), pairs])


def recover(*, squared_norm, readings, errors):
    """Return matrix and a row-sum operator error including coefficient rounding."""
    import numpy as np
    if (len(readings) != 16 or len(errors) != 16 or not 0 < squared_norm < np.inf
            or not all(isfinite(v) for v in readings) or not all(0 <= e < np.inf for e in errors)):
        raise ValueError("expected 16 readings and hard errors at positive norm")
    power = Fraction(squared_norm)
    y = [Fraction(v)/power for v in readings]
    e = [Fraction(v)/power for v in errors]
    matrix = np.zeros((4, 4), complex)
    budget = [Fraction(0)]*4
    for i in range(4):
        matrix[i, i] = float(y[i])
        budget[i] = e[i]+abs(Fraction(matrix[i, i].real)-y[i])
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        r = 4+2*k
        mean = (y[i]+y[j])/2
        real, imag = y[r]-mean, mean-y[r+1]
        matrix[i, j] = complex(real, imag)
        matrix[j, i] = matrix[i, j].conjugate()
        # Use |Re|+|Im| to avoid rounding down a modulus.
        width = (e[r]+e[r+1]+e[i]+e[j]
                 +abs(Fraction(matrix[i, j].real)-real)+abs(Fraction(matrix[i, j].imag)-imag))
        budget[i] += width
        budget[j] += width
    peak = max(budget)
    limit = float(peak)
    if Fraction(limit) < peak:
        limit = nextafter(limit, float("inf"))
    if not isfinite(limit):
        raise ArithmeticError("nonfinite operator budget")
    return dict(matrix=matrix, operator_error=limit)
