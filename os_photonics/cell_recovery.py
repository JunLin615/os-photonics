"""Extrapolate readings from linear deposition at matched subcell phases."""
from fractions import Fraction as F
from math import factorial
import numpy as np
from .cooling_points import reset_weight
from .cooling_receiver import _basis
from .thermal_receiver import _intervals


def weights(factors, *, even=False):
    """Cancel quadratic and, on three grids, cubic or (even=True) quartic error."""
    if len(factors) not in (2, 3) or len(set(factors)) != len(factors) or any(
            type(r) is not int or r < 1 for r in factors):
        raise ValueError("need two or three distinct positive integer refinements")
    a, b, *rest = (F(1, r) for r in factors)
    if not rest:
        return [b*b/(b*b-a*a), a*a/(a*a-b*b)]
    if even:
        xs = [F(1,r*r) for r in factors]
        return [y*z/((x-y)*(x-z)) for x,y,z in (xs,xs[1:]+xs[:1],xs[2:]+xs[:2])]
    c, = rest
    raw = [(b-c)/a**2, (c-a)/b**2, (a-b)/c**2]
    return [w/sum(raw) for w in raw]


def spatial_error(*, fractions, power_W, cells, factors, length_m, conductivity_W_mK,
                  capacity_J_m3K, history, receivers_m, gates, offsets_s, activation_s,
                  tau_s, order, method="linear"):
    """Absolute K bound for finite retained modes only, zero state at activation.

    Use exact rational source positions relative to the cube side. Geometry,
    pulses and gates must already be validated by cooling_points.track.
    """
    coeff = weights(factors, even=method=="gaussian5")
    x = [[F(v) for v in row] for row in fractions]
    if (type(cells) is not int or cells <= 0 or len(x) != len(power_W)
            or any(len(row) != 3 for row in x) or any(w < 0 for w in power_W)):
        raise ValueError("invalid source fractions or base grid")
    if (method not in ("linear", "cubic", "folded", "gaussian5")
            or (method in ("cubic","folded") and len(factors)!=2)
            or (method=="gaussian5" and len(factors)!=3)):
        raise ValueError("use three factors for gaussian5, two for cubic/folded, two or three for linear")
    margin = {"cubic":1,"gaussian5":2}.get(method,0)
    for row in x:
        for v in row:
            if method == "folded":
                if not 0 <= v <= 1 or cells*min(factors) < 4:
                    raise ValueError("invalid mixed-boundary grid")
                continue
            phases = [cells*r*v-F(1,2) for r in factors]
            if any(u < margin or u > cells*r-1-margin for u, r in zip(phases, factors)):
                raise ValueError("source outside center hull")
            if method == "linear" and len({u % 1 for u in phases}) != 1:
                raise ValueError("subcell phases differ")
    degree = len(factors)+1
    # Each axis is at most 1.5 cell widths from the generating point.
    remainder = sum(abs(float(w))*(1.5*np.sqrt(3)/(cells*r))**degree
                    for w,r in zip(coeff, factors))/factorial(degree)
    if method == "gaussian5":
        # Uniform cell volume plus the center displacement has sixth
        # directional moment <= 25/8 and constant moments through five.
        degree = 6
        remainder = sum(abs(float(w))*(25/8)/(cells*r)**6
                        for w,r in zip(coeff, factors))/factorial(6)
    elif method != "linear":
        # The fourth moment along any unit direction is at most
        # 3*(5/12)^2, since each axis has fourth moment <= 41/80.
        degree = 4
        remainder = sum(abs(float(w))*3*(5/12)**2/(cells*r)**4
                        for w,r in zip(coeff, factors))/factorial(4)
    n = np.arange(order)
    q = np.pi**2*(n[:,None,None]**2+n[None,:,None]**2+(n+.5)**2)
    rate = q*conductivity_W_mK/(capacity_J_m3K*length_m**2)
    norm = np.where(n, 2., 1.)
    amp = 2*norm[:,None,None]*norm[None,:,None]*sum(power_W)/(length_m*conductivity_W_mK*q)
    amp *= sum(g*np.exp(-rate*a)*(-np.expm1(-rate*(b-a))) for a,b,g in history)
    amp *= remainder*q**(degree/2)
    boxes = _intervals(receivers_m, length_m)
    basis = _basis(boxes, n)
    if len(offsets_s) != len(boxes):
        raise ValueError("one delay per receiver required")
    result = np.zeros((len(gates), len(boxes)))
    for i, (start, width) in enumerate(gates):
        d = start-activation_s+width
        if d == 0:
            continue
        kernel = amp*reset_weight(rate*d, d/tau_s)*(-np.expm1(-d/tau_s))
        for j, (u,v,w) in enumerate(zip(*basis)):
            row = kernel*np.exp(-rate*(activation_s+offsets_s[j]))
            result[i,j] = np.sum(row*abs(u[:,None,None]*v[None,:,None]*w))
    if not np.isfinite(result).all():
        raise ArithmeticError("unresolved spatial remainder")
    return result


def allocate(*, candidates, max_cells, max_amplification=None):
    """Minimize the sixth-order coefficient for three distinct cubic grids."""
    from itertools import combinations
    cap = None if max_amplification is None else F(str(max_amplification))
    if (type(max_cells) is not int or max_cells<=0 or len(candidates)<3
            or any(type(n) is not int or n<6 for n in candidates)
            or len(set(candidates))!=len(candidates) or (cap is not None and cap<1)):
        raise ValueError("provide distinct grid sizes, total cell and amplification limits")
    best = None
    for grids in combinations(sorted(candidates),3):
        cost = sum(n**3 for n in grids)
        if cost > max_cells:
            continue
        coeff = weights(grids,even=True)
        amplification = sum(map(abs,coeff))
        if cap is not None and amplification>cap:
            continue
        scale = sum(abs(w)/n**6 for w,n in zip(coeff,grids))
        item = (scale,amplification,cost,grids)
        if best is None or item < best:
            best = item
    if best is None:
        return None
    scale,amp,cost,grids = best
    return dict(grids=grids,scale=scale,amplification=amp,cells=cost,coeff=weights(grids,even=True))
