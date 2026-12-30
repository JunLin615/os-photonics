"""Optimize a shared piecewise-linear modulation preserving per-state moments."""
from fractions import Fraction as F
from math import comb
import json
import sys

from .pupil_budget import _span
from .pupil_gauge import _prepare
from .sector_pupil import _number


def _moments(knots,states,grid,order):
    # Integrate products of two linear splines times x^k on their common grid.
    def density(row):
        return [2*p/(knots[min(len(row)-1,i+1)]-knots[max(0,i-1)]) for i,p in enumerate(row)]
    heights = list(map(density,states))
    rows = [[F(0)]*len(grid) for _ in range(2*(order+1))]
    edges = sorted(set(knots+grid))
    i = j = 0
    for a,b in zip(edges,edges[1:]):
        if a<knots[0] or b>knots[-1]:
            continue
        while a>=knots[i+1]:
            i += 1
        while a>=grid[j+1]:
            j += 1
        length = b-a
        t = (a-grid[j])/(grid[j+1]-grid[j])
        dt = length/(grid[j+1]-grid[j])
        for k in range(order+1):
            ints = [length*sum(comb(k,s)*a**(k-s)*length**s/(s+q+1)
                               for s in range(k+1)) for q in range(3)]
            for state,values in enumerate(heights):
                slope = (values[i+1]-values[i])/(knots[i+1]-knots[i])
                v,dv = values[i]+(a-knots[i])*slope,length*slope
                row = rows[state*(order+1)+k]
                total = v*ints[0]+dv*ints[1]
                right = t*total+dt*(v*ints[1]+dv*ints[2])
                row[j] += total-right
                row[j+1] += right
    return rows


def _project(rows,point):
    # Choose the least saturated entries first for correction. Any
    # remaining excess is removed by a common radial contraction.
    table = [list(row) for row in rows]
    pivots = []
    for i in sorted(range(len(point)),key=lambda k:abs(point[k])):
        j = len(pivots)
        pivot = max(range(j,len(table)),key=lambda k:abs(table[k][i]),default=None)
        if pivot is None or not table[pivot][i]:
            continue
        pivots.append(i)
        table[j],table[pivot] = table[pivot],table[j]
        table[j] = [x/table[j][i] for x in table[j]]
        for k,row in enumerate(table):
            if k!=j and row[i]:
                table[k] = [a-row[i]*b for a,b in zip(row,table[j])]
    for row,i in zip(table,pivots):
        point[i] -= sum(x*y for x,y in zip(point,row))
    scale = max(F(1),max(map(abs,point)))
    return [x/scale for x in point]


def solve(*,offsets_nm,scale_nm,anchor_nm,compensation_nm,slope,curvature,powers_by_state,
          standards_x,order,maximum,response_W,grid_x=None):
    """response_W is the change per unit modulation hat on the modulation grid."""
    import numpy as np
    from scipy.optimize import linprog

    size = len(response_W)-1
    if (type(order) is not int or not 0<=order<=4 or not 2<=size<=256 or
            not 1<=len(standards_x)<=32):
        raise ValueError("require order 0–4, 2–256 panels and 1–32 standards")
    states = [[F(v) if isinstance(v,str) else _number(v) for v in row] for row in powers_by_state]
    if len(states)!=2 or any(len(row)!=len(offsets_nm) or not row or min(row)<0 for row in states):
        raise ValueError("give two nonnegative power rows in knot order")
    powers = [str(a+b) for a,b in zip(*states)]
    status,prepared = _prepare(offsets_nm,scale_nm,anchor_nm,compensation_nm,slope,curvature,
                               powers,standards_x,maximum,32)
    if status!="ready":
        return dict(status=status,reason="passivity not established")
    knots,_,_,cap = prepared
    grid = [F(2*i,size)-1 for i in range(size+1)]
    if grid_x is not None:
        grid = [F(x) if isinstance(x,str) else _number(x) for x in grid_x]
        if (len(grid)!=size+1 or grid[0]!=-1 or grid[-1]!=1
                or any(x>=y for x,y in zip(grid,grid[1:]))):
            raise ValueError("match response_W on an increasing grid from −1 to 1")
    fixed = set(map(_number,standards_x))
    if not fixed.issubset(grid):
        raise ValueError("place every standard on a modulation knot")
    free = [i for i,x in enumerate(grid) if x not in fixed]
    if not free:
        raise ValueError("need at least one free knot")
    transfer = list(map(_number,response_W))
    weights = [transfer[i] for i in free]
    rows = [[row[i] for i in free] for row in _moments(knots,states,grid,order)]
    peak = max(map(abs,weights)) or F(1)
    trial = linprog([-float(x/peak) for x in weights],A_eq=np.array(rows,dtype=float),
                    b_eq=np.zeros(len(rows)),bounds=(-1,1),method="highs-ds",
                    options={"primal_feasibility_tolerance":1e-10,
                             "dual_feasibility_tolerance":1e-10})
    if not trial.success:
        return dict(status="unresolved",reason="floating search failed")
    point = _project(rows,[F(str(v)) for v in trial.x])
    if any(sum(a*b for a,b in zip(row,point)) for row in rows):
        raise ArithmeticError("uncorrected moment residual")
    value = sum(a*b for a,b in zip(weights,point))
    if value<0:
        point = [-x for x in point]
    modulation = [F(0)]*len(grid)
    for i,x in zip(free,point):
        modulation[i] = cap*x
    # Any multiplier is valid. The support over the unit box equals
    # the one-norm after subtracting a linear combination of equalities.
    dual = [-peak*F(str(v)) for v in trial.eqlin.marginals]
    bound = sum(abs(x-sum(y*m for y,m in zip(column,dual)))
                for x,column in zip(weights,zip(*rows)))
    if bound<abs(value):
        raise ArithmeticError("dual below witness")
    slope = max(abs((b-a)/(y-x)) for a,b,x,y in zip(modulation,modulation[1:],grid,grid[1:]))
    return dict(status="bounded",max_slope_per_nm=str(slope/_number(scale_nm)),modulation=list(map(str,modulation)),
                multipliers=list(map(str,dual)),change_W=_span([cap*abs(value),cap*bound]))


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
