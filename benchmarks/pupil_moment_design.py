"""Count-aware moment multipliers, #7 comment 8229006979."""
from fractions import Fraction as F
import math
import numpy as np
from scipy.optimize import linprog
from pupil_moment_counts import capture, check, solve, prepare, enclose, ball, ctx, _moment
from pupil_gauge_spline import columns, scatter


def design(point,radius):
    # Box support of a modulated density with bounded moments.
    # Dual objective: .05 ||target - M^T y||_1 + radius ||y||_1,
    # allowing an extra unpenalized common constant for fixed power.
    target,matrix = columns(12,192,point,scatter)
    constant = matrix[0]+matrix[4]
    trial = linprog(-target,A_ub=np.r_[matrix,-matrix],b_ub=np.full(16,radius),
                    A_eq=constant[None,:],b_eq=[0],bounds=(-.05,.05),
                    options={"primal_feasibility_tolerance":1e-10,
                             "dual_feasibility_tolerance":1e-10})
    assert trial.success
    upper,lower = np.split(trial.ineqlin.marginals,2)
    y = lower-upper
    cost = radius*np.linalg.norm(y,1)
    y[[0,4]] -= trial.eqlin.marginals[0]
    assert abs(cost+.05*np.linalg.norm(target-y@matrix,1)+trial.fun)<1e-10
    return [str(F(str(v))) for v in y]


def models():
    _,point,numeric,grid,studies,multipliers = prepare()
    options = [(0,multipliers)]
    for radius in (.0001,.0002,.001):
        weights = design(numeric,radius)
        y = list(map(ball,weights))
        studies.append((studies[1][0],[y[:4],y[4:]]))
        options.append((radius,weights))
    nominal,_,bounds = enclose(point,grid,studies,192)
    assert nominal>ball(".00001280680") and nominal<ball(".00001280682")
    knots = [F(-1),F(-1,3),F(1,3),F(1)]
    moments = [str(sum(p*_moment(knots,i,k) for i,p in enumerate(point[j:8:2])))
               for j in (0,1) for k in range(4)]
    for (radius,weights),bound in zip(options,bounds[1:]):
        residual = math.ceil(float(bound)*1e9)*1e-9
        assert ball(residual)>bound
        yield radius,dict(source="synthetic moment design",moments=moments,
                          multipliers_W=weights,residual_W=residual,nominal_W=[.00001280680,.00001280682])


if __name__=="__main__":
    with ctx.workprec(112):
        cases = list(models())
    for radius,model in cases:
        for conditional in (False,True):
            passes = 0
            for level in (10**6,10**8,10**10,10**12):
                for ppm in (0,10):
                    args = capture(model,level,ppm)
                    result = solve(**args,conditional=conditional)
                    check(result)
                    lo,hi = result["power_W"]
                    passes += lo>0 and hi-lo<1e-4
                    if level==10**10:
                        print(radius,conditional,ppm,model["residual_W"],lo,hi)
            print("passes",passes)
