"""Conditional curvature study, #7 comment 8229419291."""
from fractions import Fraction as F
import json
import sys
from math import ceil
import numpy as np

from os_photonics.pupil_channel_smooth import solve
from pupil_channel_blind import blind_integral, calibration, capture, ctx, design, observation, read
from pupil_gauge import request
from os_photonics.pupil_gauge import _bernstein


def limit(plan):
    h = [F(0),F(1,4),F(0),F(-5,4),F(0),F(1)]
    peak = 0
    for row in plan["coefficients"]:
        q = list(map(F,row))
        slack = -np.convolve(q,q)
        slack[0] += 1
        delta = np.convolve(slack,np.convolve(h,h))
        second = [v*k*(k-1)/2 for k,v in enumerate(delta) if k>=2]
        peak = max(peak,max(map(abs,_bernstein(second,64))))
    return ceil(8*peak)/8


def samples(case,plan,n,a,level):
    rng = np.random.default_rng(13920+int(np.log10(level)))
    rows = []
    for state in (0,1,"tail"):
        for x in ([None] if state=="tail" else [i*2/n-1 for i in range(n+1)]+[33/512]):
            value = 0
            if x is not None:
                q = sum(float(F(c))*x**k for k,c in enumerate(plan["coefficients"][state]))
                value = q+a*(1-q*q)*(x*(x*x-1)*(x*x-.25))**2
            t,c,u,v = map(int,rng.poisson([level*(1+value)/2+300,level*(1-value)/2+500,3000,5000]))
            key = "line"+str(len(rows))
            rows.append(dict(state=state,x=x,id=key,T=t,C=c,split="holdout" if x==33/512 else "fit",
                             dark=dict(id="dark"+key,T=u,C=v,duration_ratio=10)))
    return dict(case,frames=rows)


def main():
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    change = blind_integral(plan)
    _,_,point,_,_,_ = request(exact=True)
    M = limit(plan)
    template = capture(model,plan,10**12)
    del template["cubic"]
    template.update(curvature=M,source="synthetic independent smooth standards",
                    knots=[-1,"-1/3","1/3",1],powers=[list(map(str,point[j:8:2])) for j in (0,1)])
    for a in (0,-.1,-.5,.5):
        exact = F(str(a))*change
        args = dict(observation(model,float(F(plan["nominal_contrast"])+exact),10**12,10),risk=.005)
        for n in (16,128,256):
            for level in (10**8,10**12):
                case = samples(template,plan,n,a,level)
                if "--export" in sys.argv:
                    if a==-.5 and n==128 and level==10**12:
                        print(json.dumps(case))
                        return
                    continue
                fit = solve(**case)
                bad = solve(**dict(case,curvature=0))
                row = dict(a=a,n=n,level=level,M=M,status=fit["status"],zero=bad["status"])
                if fit["status"]=="outer_only":
                    error = fit["contrast_error"]
                    lo,hi = read(**args,contrast_error=error)["power_W"]
                    row.update(error=error,power_W=[lo,hi],passes=lo>0 and hi-lo<1e-4,
                               covers=lo<=model["nominal_W"][0] and model["nominal_W"][1]<=hi,
                               encloses=F(str(error[0]))<=exact<=F(str(error[1])))
                print(json.dumps(row),flush=True)


if __name__=="__main__":
    main()
