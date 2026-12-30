"""Equal photon budget over two marker exposures, #7 comment 8225815199."""
from copy import deepcopy
from fractions import Fraction
import numpy as np
from os_photonics.pupil_marker import compare
from os_photonics.pupil_choice import rank
from pupil_choice import candidates,integrate,limits,data


def brute(result,fit):
    boxes = np.array([[float(Fraction(x)) for x in box] for box in fit["fit_boxes"]])
    possible = {}
    for score in result["scores"]:
        p,q = np.array(score["shares"]).T
        possible[score["id"]] = p[:,None]-q<=result["width"]
    for row in result["pairs"]:
        x,y = row["ids"]
        mask = possible[x]&possible[y]
        direct = np.max(np.where(mask&mask.T,boxes[:,1,None]-boxes[:,0],0))
        assert abs(direct-row["diameter_nm"])<=1e-10


def run(marker,ids,options,fraction,seed,held):
    rng = np.random.default_rng(seed)
    trial = deepcopy(marker)
    shares = []
    for key,g in zip(ids,(1.0002,.9998)):
        row = options[key]
        a,b = integrate(row,[534.375],8)[:,0]
        t,net = (1-fraction)*a+fraction*b
        p = g*t/(g*t+net-t)
        shares.append(p)
        t,c,x,y = map(int,rng.poisson([5e7*p+300,5e7*(1-p)+500,3000,5000]))
        trial["frames"].append(dict(row,T=t,C=c,split="fit",
                                    dark=dict(id="off"+key,T=x,C=y,duration_ratio=10)))
    result = compare(**trial)
    widths = []
    for key,p in zip(ids,shares):
        a,b = limits(result,key)
        assert a<=p<=b
        widths.append(b-a)
    low,high = result["holdout"][0]["share"]
    assert low<=held<=high and any(x<=534.375<=y for x,y in result["fit_nm"])
    span = result["fit_nm"][-1][1]-result["fit_nm"][0][0]
    print(ids,result["fit_nm"],result["status"],widths,high-low)
    print("Pass",max(widths)<=.001 and span<=.005 and high-low<=.01 and result["status"]=="not_excluded")
    return trial


def experiment(fraction,total,seed,new_seed):
    marker,held = data(fraction,total,seed)
    options = {r["id"]:dict(r,gain_ratio=[.9998,1.0002]) for r in candidates()}
    for width in (None,.0005):
        marker["mixture"]["box_nm"] = width
        fit = compare(**marker)
        decision = rank(fit=fit,candidates=list(options.values()),width=.001,paired=True)
        brute(decision,fit)
        best = min(decision["pairs"],key=lambda x:x["diameter_nm"])
        print(width,len(fit["fit_boxes"]),best)
    greedy = [x["id"] for x in sorted(decision["scores"],key=lambda x:x["diameter_nm"])[:2]]
    print("Top two",next(x for x in decision["pairs"] if set(x["ids"])==set(greedy)))
    trial = run(marker,decision["pair"],options,fraction,new_seed,held)
    run(marker,greedy,options,fraction,new_seed,held)
    return trial


if __name__=="__main__":
    experiment(.25,1e7,7591,7641)
    experiment(.75,1e6,7592,7642)
