"""Independent finite windows at fixed calibration budget. #7 comment 8230631964."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import mpmath as mp
import numpy as np

from pupil_channel_band import average, design
from pupil_channel_smooth import samples, solve


def blind(plan,powers):
    # State 0, -1/64 <= x <= 0. Every fit/held point lies outside the
    # interior. The perturbation is C² at both joins and antisymmetric.
    width = F(1,64)
    q = list(map(F,plan["coefficients"][0]))
    assert sum(abs(c)*width**k for k,c in enumerate(q))+20*F(1,4)**3<1
    h = np.convolve([F(0)]*3+[F(20)],np.convolve([1,-3,3,-1],[-1,2]))
    assert sum(c/(i+1) for i,c in enumerate(h))==0
    # On this support the source density is affine between ±1/3.
    left,right = (F(p)*3/2 for p in powers[0][1:3])
    slope = (right-left)*3/2
    exact = width**2*slope*sum(c/(i+2) for i,c in enumerate(h))
    x,w = np.polynomial.legendre.leggauss(8)
    t = (x+1)/2
    y = 20*t**3*(1-t)**3*(2*t-1)
    density = np.interp((t-1)/64,[-1/3,1/3],[float(left),float(right)])
    assert exact and abs(w@y)<1e-15
    assert abs(w@(y*density)/128-float(exact))<1e-17
    return float(exact)


def windows(plan,n):
    with mp.workdps(60):
        for j,row in enumerate(plan["coefficients"]):
            for i in range(n):
                a,b = F(2*i,n)-1,F(2*i+2,n)-1
                assert b<=-F(1,64) or a>=0 or a<=-F(1,64)<0<=b
                yield j,[float(a),float(b)],average(list(map(F,row)),a,b,0,1/(b-a))


def capture(means,budget,level,truth):
    rng = np.random.default_rng(14360+int(np.log10(budget)))
    for i,(j,window,pair) in enumerate(means):
        y = pair[truth]
        a,b,u,v = map(int,rng.poisson([level*(1+y)/2+300,level*(1-y)/2+500,3000,5000]))
        yield dict(id="band"+str(i),state=j,window=window,T=a,C=b,
                   dark=dict(id="db"+str(i),T=u,C=v,duration_ratio=10))


def main():
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    raw = json.loads(path.read_text())["calibration"]
    template = {k:v for k,v in raw.items() if k not in
                ("response","matched_hats","peak_error","slope","shared_slope","panels")}
    template.update(source="synthetic point and uniform windows",uniform_windows=True)
    plan = design(**template["model"])
    delta = blind(plan,template["powers"])
    for n in (16,128):
        means = list(windows(plan,n))
        for budget in (10**8,10**12):
            for mode,count in (("points",2*n+5),("joint",4*n+5)):
                level = budget/count
                case = samples(template,plan,n,0,level)
                for row in case["frames"]:
                    x = row["x"]
                    if x is not None:
                        assert (512*x).is_integer() and not -1/64<x<0
                for truth,M in ((0,1.25),(1,1.25),(1,20000)):
                    bands = list(capture(means,budget,level,truth)) if mode=="joint" else []
                    data = dict(case,bands=bands,curvature=M)
                    assert len(bands)+len(case["frames"])==count
                    if "--export" in sys.argv:
                        if n==128 and budget==10**12 and bands and truth and M==1.25:
                            print(json.dumps(data))
                            return
                        continue
                    out = solve(**data)
                    print(json.dumps(dict(n=n,budget=budget,mode=mode,comb=truth,M=M,
                                          blind_contrast_shift=delta,status=out["status"],
                                          floor=out.get("curvature_min"),
                                          conflicts=sum(r["conflict"] for r in out.get("bands",[])))),
                          flush=True)


if __name__=="__main__":
    main()
