"""Calibration budgets for a dedicated cubic channel, #7 comment 8229094888."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
from pupil_gauge import request, densities
import numpy as np
from scipy.optimize import linprog

from os_photonics.pupil_channel_lines import solve
from pupil_moment_channel import calibration, ctx, design, independent, observation, solve as read


def capture(model,plan,level):
    rng = np.random.default_rng(13820+int(np.log10(level)))
    rows = []
    for state in (0,1,"tail"):
        for x in ([None] if state=="tail" else [-1,-.5,.5,1,0]):
            value = 0 if x is None else sum(float(F(c))*x**k for k,c in enumerate(plan["coefficients"][state]))
            t,c,u,v = map(int,rng.poisson([level*(1+value)/2+300,level*(1-value)/2+500,3000,5000]))
            key = "line"+str(len(rows))
            rows.append(dict(state=state,x=x,id=key,T=t,C=c,split="holdout" if x==0 else "fit",
                             dark=dict(id="dark"+key,T=u,C=v,duration_ratio=10)))
    return dict(source="independent cubic standards",kind="synthetic",model=model,risk=.005,
                gain=[.99999,1.00001],frames=rows,maximum=.05,cubic=True,known_states=True,
                independent_response=True,balanced_kernel=True,stationary=True,stable_dark=True,
                simultaneous=True,independent_poisson=True,unsaturated=True)


def verify(result,case,plan):
    _,rays,point,_,_,_ = request()
    z,w,_,_ = rays
    weights = densities(z,point)*w[:,None]
    envelope = 0.
    for j in (0,1):
        rows = [r for r in case["frames"] if r["state"]==j]
        limits = np.array([result["counts"][r["id"]] for r in rows])
        matrix = np.vander([r["x"] for r in rows],4,increasing=True)
        y = np.array([float(F(c)) for c in plan["coefficients"][j]])
        assert np.all(limits[:,0]<=matrix@y) and np.all(matrix@y<=limits[:,1])
        peak = 0.
        for values in product(*limits[:4]):
            delta = np.linalg.solve(matrix[:4],values)-y
            error = np.polynomial.polynomial.polyval(z/24,delta)
            assert np.max(abs(error))<=result["uniform"]+1e-13
            peak = max(peak,abs(weights[:,j]@error)+case["maximum"]*(weights[:,j]@abs(error)))
        envelope += peak
        for i,sign in enumerate((1,-1)):
            lp = linprog(sign*matrix[-1],A_ub=np.r_[matrix[:4],-matrix[:4]],
                         b_ub=np.r_[limits[:4,1],-limits[:4,0]],bounds=(None,None))
            assert lp.success and abs(sign*lp.fun-result["holdout"][j]["contrast"][i])<1e-10
    a,b = result["counts"]["line10"]
    assert a<=0<=b
    assert envelope + max(-a,b)*(1-weights.sum())<=result["weighted"]+1e-13


if __name__=="__main__":
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    value = independent(plan)
    for level in (10**8,10**10,10**12):
        case = capture(model,plan,level)
        result = solve(**case)
        assert result["status"]=="outer_only"
        verify(result,case,plan)
        bad = deepcopy(case)
        bad["frames"][4].update(T=level*99//100+300,C=level//100+500)
        mismatch = solve(**bad)
        assert mismatch["status"]=="holdout_mismatch"
        assert all(mismatch[key]==result[key] for key in ("uniform","weighted","holdout"))
        for science in (10**10,10**12):
            args = dict(observation(model,value,science,10),risk=.005)
            for key in ("uniform","weighted"):
                power = read(**args,contrast_error=result[key])
                lo,hi = power["power_W"]
                assert lo<=.00001280681<=hi
                print(level,science,key,result[key],lo,hi,lo>0 and hi-lo<1e-4,flush=True)
