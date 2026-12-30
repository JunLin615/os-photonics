"""Enclose the full image of a clock expansion, including finite exposure ratios."""
from math import comb
import numpy as np


def _controls(model, left, span):
    c = model["coeff"]
    n = c.shape[-1]-1
    bern = np.array([[comb(i, j)/comb(n, j) for j in range(n+1)] for i in range(n+1)])
    powers = np.zeros((len(left), n+1, n+1))
    for j in range(n+1):
        for k in range(j, n+1):
            powers[:, j, k] = comb(k, j)*left**(k-j)*span**j
    numerator = np.einsum("pij,abj->abpi", bern@powers, c)
    ratios = 1+left[:, None]+span[:, None]*np.linspace(0., 1., n+1)
    numerator[model["divided"]] /= ratios
    return numerator


def ranges(*, model, offsets, panels=1, padding_K=0.):
    """Return gate and receiver minima/maxima outer bounds in kelvin.

    Convert numerator and denominator to the same Bernstein degree.
    The positive denominator makes each ratio a convex combination
    of coefficient ratios. The input error already bounds the quotient.
    """
    a, b = map(float, offsets)
    if (not -model["radius"] <= a <= b <= model["radius"] or type(panels) is not int
            or panels < 1 or not 0 <= padding_K < np.inf):
        raise ValueError("invalid offset range, panels or padding")
    edges = np.linspace(a, b, panels+1)
    left, span = edges[:-1], np.diff(edges)
    numerator = _controls(model, left, span)
    err = model["error_K"]+padding_K
    lower = numerator.min(axis=(-1, -2))-err
    upper = numerator.max(axis=(-1, -2))+err
    if not np.isfinite([lower, upper]).all():
        raise ArithmeticError("unresolved clock range")
    return dict(lower_K=lower, upper_K=upper, center_K=lower/2+upper/2,
                radius_K=upper/2-lower/2)


def forecast(*, model, boxes, panels=1, padding_K=0.):
    """Union scaled rational hulls, preserving offset/amplitude box pairing."""
    low, high = np.inf, -np.inf
    for a, b, x, y in boxes:
        if not 0 <= x <= y < np.inf:
            raise ValueError("invalid amplitude")
        row = ranges(model=model, offsets=(a, b), panels=panels, padding_K=padding_K)
        lo, hi = row["lower_K"], row["upper_K"]
        low = np.minimum(low, np.minimum(x*lo, y*lo))
        high = np.maximum(high, np.maximum(x*hi, y*hi))
    if not np.isfinite([low, high]).all():
        raise ArithmeticError("empty or unbounded forecast")
    return np.stack((low, high), axis=-1)


def batch_forecast(*, model, boxes, padding_K=0.):
    """One Bernstein panel per box, evaluated in bounded batches."""
    if not 0 <= padding_K < np.inf:
        raise ValueError("invalid padding")
    low, high = np.inf, -np.inf
    err = model["error_K"]+padding_K
    for start in range(0, len(boxes), 256):
        block = np.asarray(boxes[start:start+256], float)
        a, b, x, y = block.T
        if (not np.isfinite(block).all() or np.any(a > b) or np.any(x > y)
                or np.any(x < 0) or np.max(abs(block[:, :2])) > model["radius"]):
            raise ValueError("invalid boxes")
        num = _controls(model, a, b-a)
        l = num.min(axis=-1)-err[..., None]
        h = num.max(axis=-1)+err[..., None]
        low = np.minimum(low, np.minimum(x*l, y*l).min(axis=-1))
        high = np.maximum(high, np.maximum(x*h, y*h).max(axis=-1))
    if not np.isfinite([low, high]).all():
        raise ArithmeticError("empty or unbounded forecast")
    return np.stack((low, high), axis=-1)
