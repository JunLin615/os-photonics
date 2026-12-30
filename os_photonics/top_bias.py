"""Separate deposition and stencil errors in steady top moments."""
import numpy as np
from .top_moment import response


def split(*, points_m, power_W, length_m, conductivity_W_mK, mode, cells):
    """From cell loads only, return the leading stencil bias and two continuous readings."""
    case = dict(points_m=points_m, power_W=power_W, length_m=length_m,
                conductivity_W_mK=conductivity_W_mK, mode=mode)
    grid = response(**case, cells=cells)
    point = response(**case)
    a, b = np.pi*np.asarray(mode)
    q = np.hypot(a, b)
    # Complete cubes. The basis is separable and mean values are products.
    if q == 0:
        return dict(discrete_K=grid, centers_K=point, volumes_K=point, leading_K=0.)
    r = q/(2*cells)
    box = np.prod(np.sinc(np.asarray(mode)/(2*cells)))*np.sinh(r)/r
    x, y, z = np.asarray(points_m).T/length_m
    depth = np.exp(q*(z-1))*(-np.expm1(-2*q*z))/((1+np.exp(-2*q))*q)
    # q_grid = q+dq/N² and scale_grid = q+ds/N² to second order.
    ds = -(a**4+b**4)/(24*q)
    dq = ds-q**3/24
    change = dq*(z/np.tanh(q*z)-np.tanh(q))-ds/q
    lead = np.asarray(power_W)@(np.cos(a*x)*np.cos(b*y)*depth*change)
    lead /= length_m*conductivity_W_mK*cells**2
    if not np.isfinite(lead):
        raise ArithmeticError("unresolved stencil bias")
    return dict(discrete_K=grid, centers_K=point, volumes_K=float(point*box),
                leading_K=float(lead))
