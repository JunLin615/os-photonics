"""Constant, linear and quadratic contributions from two signed step pairs."""
import numpy as np


def terms(*, value, inner, outer, step, offset):
    """Extrapolate terms at offset using samples at ±step and ±2 step.

    Each pair contains the negative sample first. All samples are finite
    real scalars or arrays of identical shape. Output axis zero indexes
    polynomial degree, with the factorial and offset powers included.
    """
    h, d = float(step), float(offset)
    if not 0 < h < np.inf or not np.isfinite(d):
        raise ValueError("expected positive finite step and finite offset")
    if any(np.iscomplexobj(v) for v in (value, inner, outer)):
        raise ValueError("use real observables")
    base = np.asarray(value, float)
    pairs = np.asarray([inner, outer], float)
    if (not base.size or pairs.shape != (2, 2)+base.shape or
            not np.isfinite(pairs).all() or not np.isfinite(base).all()):
        raise ValueError("expected two matched finite signed pairs")

    def response(pair, ratio):
        minus, plus = pair-base
        return np.stack(((plus-minus)*(.5*ratio), (plus+minus)*(.5*ratio*ratio)))

    r = d/h
    linear, quadratic = (4*response(pairs[0], r)-response(pairs[1], r/2))/3
    out = np.stack((base, linear, quadratic))
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite extrapolation")
    return out
