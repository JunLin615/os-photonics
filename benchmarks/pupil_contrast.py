"""Extra synthetic spectral analyzer, #7 comment 8227622578."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
import sys
import numpy as np
from os_photonics.pupil_contrast import select, match
from pupil_shutter import request, study, reference, solve, inequalities, linprog
from pupil_meter_lines import net


def rate(rays,point,pattern,red=0):
    z,w,_,_ = rays
    x = z/24
    mass = 450*w*(1+.012*x-.025*x*x)
    knots = [-24,-8,8,24]
    den = point[-1]*690*.4
    num = den*red
    for source,curve in zip(point[:8].reshape(4,2).T,np.array(pattern).reshape(4,2).T):
        power = np.interp(z,knots,source/[8,16,16,8])
        num += mass@(power*np.interp(z,knots,curve))
        den += mass@power
    return num/den


def frame(rng,key,pattern,split,total,p):
    t,c,a,b = map(int,rng.poisson([p*total+300,(1-p)*total+500,3000,5000]))
    return dict(id=key,component="contrast",contrast=pattern,order=0,
                visibility=[.9799,.9801],split=split,T=t,C=c,
                dark=dict(id="off"+key,T=a,C=b,duration_ratio=10))


if __name__=="__main__":
    data,rays,point,_,held,guard = request()
    from os_photonics.pupil_registration import solve as register
    pilot = register(**dict(study(),fiducial=reference(-25,1000000,9902,0)))
    assert pilot["compatible"]==["low"]
    meter = data["meter"]
    weights = data["optics"]["response_W"]["low"]
    truth = weights@point
    meter["response_W"] = weights[:8]
    meter["outside"]["lines"]["red"]["response_W"] = weights[-1]
    base = dict(calibration=data["calibration"],joint_extrema=True)
    result = solve(**base,meter=meter)
    points = [edge["powers"] for edge in result["joint_at_witness"]]
    args = dict(offsets_nm=meter["offsets_nm"],mixture_axes=meter["mixture_axes"],
                scale_nm=24,slope=.012,curvature=-.025,points=points,outside_totals=["46/75"])
    if "--select" in sys.argv:
        print(json.dumps(args))
        raise SystemExit
    chosen = select(**args)
    vectors = [np.array([float(F(x)) for x in p]) for p in points]
    def gap(pattern):
        a,b = [rate(rays,v,pattern) for v in vectors]
        return (a-b)/2
    best = gap(chosen["contrast"])
    assert abs(chosen["ideal_gap"][0]-best)<1e-12
    assert all(abs(gap(p))<=best+1e-12 for p in product([-1,1],repeat=8))
    patterns = [chosen["contrast"],[1,-1]*4,[1 if x>0 else -1 for x in weights[:8]]]
    levels,seed,reds = (10**8,10**10),10600,[0]*3
    if "--matched" in sys.argv:
        # Preregistration 8227690877.
        del args["points"]
        match_args = dict(args,response_W=weights)
        if "--design" in sys.argv:
            print(json.dumps(match_args))
            raise SystemExit
        design = match(**match_args)
        pattern = design["contrast"]
        red, = design["outside_contrast"]
        scale = float(F(design["scale_per_W"]))
        z,w,_,_ = rays
        for k,v in enumerate(np.eye(9)):
            if k==8:
                denominator = 46/75
            else:
                hat = np.interp(z,meter["offsets_nm"],np.eye(4)[k//2])/[8,16,16,8][k//2]
                denominator = (w*(1+.012*z/24-.025*(z/24)**2))@hat
            assert abs(rate(rays,v,pattern,red)*denominator-scale*weights[k])<1e-12
        patterns = [pattern,chosen["contrast"],pattern]
        levels,seed,reds = (10**8,10**10,10**12),10700,[red,0,0]
    for i,total in enumerate(levels):
        for j,(pattern,red) in enumerate(zip(patterns,reds)):
            rng = np.random.default_rng(seed+10*i+j)
            extra = deepcopy(meter)
            p = (1+.98*rate(rays,point,pattern,red))/2
            for split in ("fit","holdout"):
                extra["frames"].append(frame(rng,split,pattern,split,total,p))
                extra["outside"]["responses"][split] = dict(red=[.4,red])
            if "--export" in sys.argv:
                print(json.dumps(dict(base,meter=extra)))
                raise SystemExit
            fit = solve(**base,meter=extra)
            cuts = inequalities(extra,fit,rays,False)
            for sign,edge in zip((1,-1),fit["joint_at_witness"]):
                v = np.array([float(F(x)) for x in edge["powers"]])
                for key in ("fit","holdout"):
                    replay = edge["replay"][key]
                    q = (1+float(F(replay["visibility"]))*rate(rays,v,pattern,red))/2
                    assert abs(q-float(F(replay["share"])))<1e-12
                    for port,share in zip("TC",(q,1-q)):
                        x,y = net(fit,key,port)
                        brightness = float(F(replay["brightness"]))
                        tol = max(1e-4,1e-14*brightness)
                        assert x-tol<=share*brightness<=y+tol
                lp = linprog(sign*np.array(weights),A_ub=cuts,b_ub=np.zeros(len(cuts)),
                             A_eq=np.ones((1,9)),b_eq=[1],options={"primal_feasibility_tolerance":1e-10})
                assert lp.success and abs(lp.fun-sign*float(F(edge["residual_W"])))<1e-10
            a,b = fit["residual_W"]
            a,b = a-1e-9,b+1e-9
            x,y = fit["holdout"][-1]["share"]
            assert x<=p<=y and a<=truth<=b
            for interval,value in ((fit["holdout"][0]["share"],held),
                     (fit["guard_holdout"][0]["ratio"],guard),
                     (fit["calibration"]["holdout"][0]["ratio"],.7998)):
                assert interval[0]<=value<=interval[1]
            print(total,j,pattern,red,[a,b],y-x,a>0 and b-a<1e-4 and y-x<=.01,flush=True)
