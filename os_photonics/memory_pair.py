"""Separate two non-reset detector histories under independent calibration ranges."""
from fractions import Fraction as F
from itertools import product


def solve(*, histories_K, retention, pads_K, gain, initial_K):
    """Each of two models supplies a zero-state history, memory fractions and absolute pads."""
    from scipy.optimize import linprog
    from numpy import array
    def numbers(values):
        return [F(str(v)) for v in values]

    g,h = numbers(gain)
    a,b = numbers(initial_K)
    left,right = map(numbers,histories_K)
    u,v = map(numbers,retention)
    p,q = map(numbers,pads_K)
    n = len(left)
    if (not 0 < g <= h or not 0 <= a <= b or n < 2
            or any(len(x)!=n for x in (right,u,v,p,q))
            or min(p+q)<0 or min(u+v)<0 or max(u+v)>1):
        raise ValueError("supply matching histories, memory fractions and physical ranges")
    unit = max([b,*map(abs,left+right),*p,*q]) or F(1)
    # Choose gains and scaled initial signals. The free dark difference
    # centers the residual range, then both histories share the error.
    rows = [(x/unit,r,-y/unit,-s) for x,y,r,s in zip(left,right,u,v)]
    cuts = [tuple(x-y for x,y in zip(i,j)) for i in rows for j in rows]
    constraints = [(*cut,-1) for cut in cuts]
    for i in (0,2):
        for bound, sign in ((a,-1),(b,1)):
            row = [F(0)]*5
            row[i:i+2] = [-sign*bound/unit,sign]
            constraints.append(row)
    limits = [(float(g),float(h)),(0,None)]*2+[(0,None)]
    opt = linprog([0,0,0,0,1],array(constraints,float),[0]*len(constraints),
                  bounds=limits,options={"dual_feasibility_tolerance":1e-10,
                                         "primal_feasibility_tolerance":1e-10})
    if not opt.success:
        return dict(status="unresolved")
    # Clip the floating proposal back onto each exact trapezoid.
    def clip(x,lo,hi):
        return min(hi,max(lo,F(float(x))))
    chosen = []
    for i in (0,2):
        gain_i = clip(opt.x[i],g,h)
        initial = clip(F(float(opt.x[i+1]))*unit/gain_i,a,b)
        chosen.extend([gain_i,gain_i*initial/unit])

    def dot(x,y):
        return sum(i*j for i,j in zip(x,y))

    residuals = [dot(r,chosen)*unit for r in rows]
    dark = -(min(residuals)+max(residuals))/2
    # A convex average of ordered differences lower-bounds their maximum.
    weights = [max(F(0),-F(float(w))) for w in opt.ineqlin.marginals[:len(cuts)]]
    total = sum(weights) or F(1)
    normal = [dot(col,weights)/total for col in zip(*cuts)]
    corners = [(k,k*t/unit) for k,t in product((g,h),(a,b))]
    lower = min(dot(normal,x+y) for x,y in product(corners,repeat=2))*unit/4
    pad = h*max(i+j for i,j in zip(p,q))/2
    upper = (max(residuals)-min(residuals))/4+pad
    witness = [dict(gain=str(chosen[i]), initial_K=str(chosen[i+1]*unit/chosen[i]),
                    dark_K=str(dark if i==0 else 0)) for i in (0,2)]
    return dict(status="bounded", half_width_K=[str(max(F(0),lower-pad)),str(upper)],
                witness=witness)
