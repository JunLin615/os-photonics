"""Shared registration subdivisions on the augmented fit, #7 comment 8224710088."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
from unittest.mock import patch
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_joint import solve
from os_photonics.pupil_spectrometer import _masses
from pupil_design import calibration,analyzer,generate,draw,rates


def reference(cuts,n):
    # Enumerate sets of n-1 active inequalities and solve by exact elimination.
    rows = cuts+[tuple(F(-int(i==j)) for j in range(n)) for i in range(n)]
    points = set()
    for active in combinations(rows,n-1):
        a = [[F(1)]*(n+1)]+[list(row)+[F(0)] for row in active]
        for i in range(n):
            pivot = next((j for j in range(i,n) if a[j][i]),None)
            if pivot is None:
                break
            a[i],a[pivot] = a[pivot],a[i]
            a[i] = [x/a[i][i] for x in a[i]]
            for j in range(n):
                if i!=j:
                    a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
        else:
            v = tuple(row[-1] for row in a)
            if all(sum(x*y for x,y in zip(row,v))<=0 for row in rows):
                points.add(v)
    return sorted(points)


def checked(cuts,n):
    points = _masses(cuts,n)
    matrix = np.asarray(cuts,dtype=float)
    matrix /= np.maximum(1e-12,abs(matrix).max(axis=1))[:,None]
    for target in (np.arange(n),np.arange(n)%2,np.eye(n)[-1]):
        for sign in (-1,1):
            obj = sign*target
            result = linprog(obj,A_ub=matrix,b_ub=np.zeros(len(cuts)),A_eq=np.ones((1,n)),b_eq=[1],
                             options={"primal_feasibility_tolerance":1e-10,
                                      "dual_feasibility_tolerance":1e-10})
            if points:
                value = min(sum(float(x)*y for x,y in zip(p,obj)) for p in points)
                assert result.success and abs(value-result.fun)<=1e-8
            else:
                assert result.status==2
    return points


if __name__=="__main__":
    eq = tuple(map(F,[1,-1,0,0,0]))
    cuts = [eq,eq,tuple(-x for x in eq),tuple(map(F,[0,0,1,-1,0])),
            tuple(map(F,[0,0,-1,1,0])),tuple(map(F,[0,0,0,0,1])),(F(1),)*5]
    for i in range(len(cuts)+1):
        assert _masses(cuts[:i],5)==reference(cuts[:i],5)
    alignment,_ = calibration(35)
    case,share,ratio = generate(np.random.default_rng(7451),"red",analyzer(35),.005)
    t,c = rates(5,[0,1],35,.98,False)
    row = draw(np.random.default_rng(7461),"new",t/1e7+.005*690/532*.08,c/1e7+.005*690/532*.7)
    frames = case["spectrometer"]["frames"]
    extra = deepcopy(frames[5])
    extra.update(row,split="fit",analyzer_quv=[0,1,0])
    frames.insert(-1,extra)
    lower,upper = -1,1
    for grid in ((1,1),(2,1),(4,1),(4,2)):
        with patch("os_photonics.pupil_joint._masses",checked):
            result = solve(**case,alignment=alignment,visibility=[.975,.985],calibration_grid=grid)
        audit = result["spectrum"]
        print(grid,audit["vertices_per_box"],result["status"],result["residual_W"],audit["holdout"],flush=True)
        assert audit["status"]=="not_excluded"
        for record,key,x in zip(audit["holdout"],("ratio","share"),(ratio,share)):
            assert record[key][0]<=x<=record[key][1]
        lo,hi = result["residual_W"]
        assert lower-1e-10<=lo<=-.002593462983981873<=hi<=upper+1e-10
        lower,upper = lo,hi
