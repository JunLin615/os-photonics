"""Interpolate demodulated path correlations, preserving fast optical phase."""
import numpy as np
from numpy.polynomial import chebyshev as ch


def prepare(*, correlations, thickness_nm, rate_rad_nm, nodes):
    """correlations(h) returns the real DC term and doubled complex harmonics."""
    a,b = thickness_nm
    if (not 0 < a < b < np.inf or not 0 < rate_rad_nm < np.inf
            or type(nodes) is not int or nodes < 2):
        raise ValueError("invalid thickness range, phase rate or node count")
    x = ch.chebpts1(nodes)
    depths = a+(x+1)*(b-a)/2
    data = np.array([correlations(float(t)) for t in depths],complex)
    if (data.ndim != 2 or not data.shape[1] or not np.isfinite(data).all()
            or not np.all(np.diff(depths) > 0)):
        raise ValueError("need finite matching correlations at distinct nodes")
    coeff = ch.chebfit(x,data,nodes-1)
    return dict(thickness_nm=(a,b), rate_rad_nm=rate_rad_nm, coefficients=coeff)


def evaluate(model, depths_nm):
    a,b = model["thickness_nm"]
    h = np.asarray(depths_nm,float)
    if h.ndim != 1 or not np.all((h >= a) & (h <= b)):
        raise ValueError("requested depth outside interpolation interval")
    phase = np.exp(1j*model["rate_rad_nm"]*h)
    values = ch.chebval(2*(h-a)/(b-a)-1,model["coefficients"])
    out = np.zeros_like(phase)
    for row in values[::-1]:
        out = out*phase+row
    if not np.isfinite(out).all():
        raise ArithmeticError("unresolved optical phase")
    return out.real
