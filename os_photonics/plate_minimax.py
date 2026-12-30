"""Choose one spot allocation before the substrate thickness is known."""
import numpy as np
from scipy.optimize import linprog
from .common_plate import response
from .plate_coupling import vertices


def minimax(*, pairs, powers, left_power, left_bounds, thickness_nm, panels, iterations=12):
    """Bracket the smallest attainable worst primary share across a depth interval."""
    low, high = thickness_nm
    if (not 0 <= low < high < np.inf or type(panels) is not int or panels < 1
            or type(iterations) is not int or iterations < 1 or len(pairs) != len(powers)):
        raise ValueError("invalid depth range, resolution or line count")
    corners = vertices(powers=powers,left_power=left_power,left_bounds=left_bounds)
    if not corners:
        return dict(status="inconsistent_marginals")
    x = np.array(corners,float)
    h = np.linspace(low,high,panels+1)
    if not np.all(np.diff(h) > 0):
        raise ArithmeticError("unresolved depth spacing")
    # Arrays are indexed by assignment vertex and depth node.
    shape = (len(x),len(h))
    counts = np.zeros((2,*shape))
    remainder = np.zeros((2,len(x),1))
    for i,(a,b) in enumerate(pairs):
        if a["rate"] != b["rate"]:
            raise ValueError("need identical phase rates for both spots")
        for line,f in ((a,x[:,i]),(b,1-x[:,i])):
            y,c = response(line,h)
            e = line.get("spatial_error",0.)
            if not 0 <= e < np.inf:
                raise ValueError("invalid spatial error")
            j = min(i,1)
            counts[j] += f[:,None]*y
            remainder[j,:,0] += f*(e+c*np.max(np.diff(h))**2/8)
    if np.any((counts-remainder).sum(0) <= 0):
        return dict(status="unresolved",reason="refine count enclosures")
    # At fixed assignment, the maximum ratio of the upper pump
    # and lower signal interpolants occurs at a grid node.
    p,s = counts
    ep,es = remainder
    pl = np.maximum(p-ep,0)
    pu,su = p+ep,s+es
    # For an upper bound use raw s-es, not endpoint clipping, which
    # can overestimate the interior lower interpolant.
    candidates = (pu/(pu+s-es)).max(1)
    best = np.eye(len(x))[np.argmin(candidates)]
    ceiling = min(1.,float(candidates.min()))
    floor = 0.
    dual = np.zeros(len(h))
    dual[0] = 1
    trial = ceiling
    solved = 0
    for _ in range(iterations):
        cost = (p-trial*(p+s)).T
        scale = np.max(p+s)
        result = linprog(np.r_[np.zeros(len(x)),1.],
                         A_ub=np.column_stack((cost/scale,-np.ones(len(h)))), b_ub=np.zeros(len(h)),
                         A_eq=[np.r_[np.ones(len(x)),0.]], b_eq=[1.],
                         bounds=[(0,None)]*len(x)+[(None,None)], method="highs")
        if not result.success:
            break
        # Use only nonnegative normalized suggestions. Neither the
        # objective nor the LP status proves an optical threshold.
        a = np.maximum(0.,result.x[:-1])
        b = np.maximum(0.,-result.ineqlin.marginals)
        if not a.sum() > 0 or not b.sum() > 0:
            break
        a /= a.sum()
        b /= b.sum()
        upper = float(np.max((a@pu)/(a@(pu+s-es))))
        lower = float(np.min((pl@b)/((pl+su)@b)))
        if upper < ceiling:
            best, ceiling = a, upper
        if lower > floor:
            dual, floor = b, lower
        solved += 1
        next_trial = float(np.max((a@p)/(a@(p+s))))
        if abs(next_trial-trial) <= 1e-12:
            break
        trial = next_trial
    if not 0 <= floor <= ceiling <= 1:
        raise ArithmeticError("inconsistent minimax bounds")
    return dict(status="bounded", interval=[floor,ceiling], left=(best@x).tolist(),
                assignments=x.tolist(), mixture=best.tolist(), iterations=solved,
                vertex_upper=np.minimum(1,candidates).tolist(),
                dual=[[float(h[i]),float(dual[i])] for i in np.flatnonzero(dual)])
