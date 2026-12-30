"""Reciprocal swap validation, #7 comment 8227748246."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.optimize import linprog
from pupil_contrast import request, match, rate, net
from os_photonics.pupil_swap_power import solve


def capture(seed,level,drift,q,scale):
    rng = np.random.default_rng(seed)
    frames,shares = [],[]
    for split in ("fit","holdout"):
        for sign in (1,-1):
            key = split+str(sign)
            d = drift if sign<0 else 1
            odds = 1.03*d*(1+sign*.98*q)/(1-sign*.98*q)
            share = odds/(1+odds)
            a,b,c,e = map(int,rng.poisson([level*share/2+300,level*(1-share)/2+500,3000,5000]))
            frames.append(dict(id=key,sign=sign,split=split,T=a,C=b,drift=[1,d],
                               dark=dict(id="off"+key,T=c,C=e,duration_ratio=10)))
            if split=="holdout":
                shares.append(share)
    return dict(source="synthetic symmetric exchange",kind="synthetic",frames=frames,
                risk=.01,gain_ratio=[.9,1.1],visibility=[.9799,.9801],photon_total=[.6,1.05],
                scale_per_W=scale,error_W=1e-9,stationary=True,symmetric_swap=True,
                independent_poisson=True,stable_dark=True,simultaneous=True,unsaturated=True),shares


def verify(case,result):
    rows,limits = [],[]
    for frame in case["frames"]:
        key,s = frame["id"],frame["sign"]
        a,b = net(result,key,"T")
        c,d = net(result,key,"C")
        l,h = frame["drift"]
        rows.extend([[1,s],[-1,-s]])
        limits.extend([np.log(b/c/l),-np.log(a/d/h)])
        for edge in result["joint_odds_endpoints"]:
            record = edge["replay"][key]
            g,u = [np.sqrt(float(F(edge[x]))) for x in ("gain_squared","odds_squared")]
            ratio,drift,ref = [float(F(record[x])) for x in ("ratio","drift","reference")]
            assert l<=drift<=h and abs(g*u**s*drift-ratio)<1e-12
            assert a-.001<=ref*ratio<=b+.001 and c-.001<=ref<=d+.001
    for sign,edge in zip((1,-1),result["joint_odds_endpoints"]):
        lp = linprog([0,sign],A_ub=rows,b_ub=limits,
                     bounds=[np.log(case["gain_ratio"]),(None,None)],
                     options={"primal_feasibility_tolerance":1e-10})
        assert lp.success and abs(np.exp(2*lp.x[1])-float(F(edge["odds_squared"])))<1e-10


if __name__=="__main__":
    data,rays,point,_,_,_ = request()
    weights = data["optics"]["response_W"]["low"]
    truth = weights@point
    design = match(offsets_nm=[-24,-8,8,24],scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]],
                   slope=.012,curvature=-.025,response_W=weights,outside_totals=["46/75"])
    q = rate(rays,point,design["contrast"],design["outside_contrast"][0])
    for i,level in enumerate((10**10,10**12)):
        for j,drift in enumerate((1,1.00004)):
            case,shares = capture(10800+10*i+j,level,drift,q,design["scale_per_W"])
            if "--export" in sys.argv and i==1 and j==0:
                print(json.dumps(case))
                raise SystemExit
            if "--export" in sys.argv:
                continue
            result = solve(**case)
            verify(case,result)
            l,h = result["residual_W"]
            assert l<=truth<=h
            for row,target in zip(result["holdout"],shares):
                a,b = row["share"]
                assert a<=target<=b and b-a<=.01
            print(level,drift,l,h,l>0 and h-l<1e-4)
            bad = deepcopy(case)
            bad["frames"][-1]["T"] += level//8
            rejected = solve(**bad)
            assert rejected["status"]=="holdout_mismatch" and rejected["residual_W"]==[l,h]
            if j:
                wrong = solve(**dict(case,frames=[dict(r,drift=[1,1]) for r in case["frames"]]))
                print("ignored",wrong["status"],wrong.get("residual_W"))
