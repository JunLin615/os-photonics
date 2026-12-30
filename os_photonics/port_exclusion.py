"""Necessary passivity tests for complex wave data with correlated errors."""
from itertools import product
import numpy as np


def exclude(*, incident, outgoing, input_radius, output_radius, modes, margin):
    """Columns are drives. Each (input,output) mode has a real coefficient in [-1,1]."""
    x, y = np.asarray(incident, complex), np.asarray(outgoing, complex)
    a, b = np.asarray(input_radius, float), np.asarray(output_radius, float)
    if (x.ndim != 2 or x.shape != y.shape or min(x.shape) < 1 or len(modes) > 12
            or a.shape != (x.shape[1],) or a.shape != b.shape or np.any(a < 0) or np.any(b < 0)
            or not all(np.isfinite(v).all() for v in (x, y, a, b)) or not 0 <= margin < np.inf):
        raise ValueError("invalid waves, uncertainty or numerical margin")
    shifts = []
    for pair in modes:
        dx, dy = [np.asarray(v, complex) for v in pair]
        if any(t.shape != x.shape or not np.isfinite(t).all() for t in (dx, dy)):
            raise ValueError("invalid input/output calibration mode")
        shifts.append((dx, dy))
    # Test both negative Gram directions and dependencies of measured inputs.
    _, vectors = np.linalg.eigh(x.conj().T@x-y.conj().T@y)
    _, _, vh = np.linalg.svd(x, full_matrices=True)
    signs = np.array(list(product((-1., 1.), repeat=len(shifts))))
    best = None
    for z in np.vstack((vectors.T, vh.conj())):
        u, v = x@z, y@z
        norm = np.linalg.norm(v)
        if norm == 0:
            continue
        axis = v/norm
        raw = norm-np.linalg.norm(u)
        values = np.array([raw])
        if shifts:
            inputs = np.array([dx@z for dx, dy in shifts])
            projected = np.array([np.vdot(axis, dy@z).real for dx, dy in shifts])
            values = norm+signs@projected-np.linalg.norm(u+signs@inputs, axis=1)
        gap = float(values.min()-(a+b)@abs(z))
        if not np.isfinite(gap):
            raise ArithmeticError("unresolved contrast")
        if best is None or gap > best["gap"]:
            best = dict(gap=gap, drive=z, analyzer=axis, nominal_gap=float(raw))
    status = "excluded" if best and best["gap"] > margin else "unresolved"
    return dict(status=status, witness=best)
