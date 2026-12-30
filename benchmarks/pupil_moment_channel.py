"""Matched dual contrast at equal total budgets, #7 comment 8229047818."""
import json
import sys
from fractions import Fraction as F
import numpy as np
from os_photonics.pupil_moment_channel import design, solve
from pupil_moment_counts import calibration, ctx, capture
from pupil_gauge import request, densities


def independent(plan):
    _,rays,point,_,_,_ = request()
    z,w,_,_ = rays
    source = densities(z,point)
    contrast = []
    for row in plan["coefficients"]:
        polynomial = np.polynomial.Polynomial([float(F(v)) for v in row])
        candidates = [-1,1]+[x.real for x in polynomial.deriv().roots() if x.imag==0 and abs(x)<=1]
        assert max(abs(polynomial(np.array(candidates))))<=1+1e-13
        contrast.append(polynomial(z/24))
    value = np.sum(source*np.array(contrast).T*w[:,None])
    assert abs(value-float(F(plan["nominal_contrast"])))<1e-12
    return value


def observation(model,value,level,ppm):
    rng = np.random.default_rng(13800+int(np.log10(level)))
    args = capture(model,level,ppm)
    for i,row in enumerate(args["frames"]):
        a,b,u,v = map(int,rng.poisson([level*(1+value)/2+300,level*(1-value)/2+500,3000,5000]))
        del row["state"],row["order"]
        args["gain"] = row.pop("gain")
        row.update(T=a,C=b,dark=dict(row["dark"],T=u,C=v))
    return args


if __name__=="__main__":
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    value = independent(plan)
    for level in (10**6,10**8,10**10,10**12):
        for ppm in (0,10):
            args = observation(model,value,level,ppm)
            for error in (0,.0001,.001):
                case = dict(args,contrast_error=error)
                if "--export" in sys.argv:
                    if ppm and level==10**10 and error==.0001:
                        print(json.dumps(case))
                        raise SystemExit
                    continue
                result = solve(**case)
                l,h = result["contrast"]
                assert l<=value<=h
                a,b = result["power_W"]
                print(level,ppm,error,a,b,a>0 and b-a<1e-4)
