"""Synthetic follow-up to #7 comment 8225719031."""
from copy import deepcopy
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.pupil_choice import rank
from os_photonics.pupil_marker import compare
from pupil_family import data,offsets,second,signals


def candidates():
    for i in range(9):
        c = 534.295+.020*i
        grid = [533.35,round(c-.010,3),round(c+.010,3),534.7]
        table = [[x,[t,t],[r,r]] for x,t,r in zip(grid,[.05,.05,.95,.95],[.95,.95,.05,.05])]
        yield dict(id="edge"+str(i),table=table,gain_ratio=[1,1])


def integrate(row,centers,n):
    x,w = np.polynomial.legendre.leggauss(n)
    grid = [wl for wl,_,_ in row["table"]]
    t = [v[0] for _,v,_ in row["table"]]
    result = []
    for profile in (offsets,second):
        pairs = []
        for center in centers:
            knots = center+np.array(profile)
            edges = sorted(set(knots)|{wl for wl in grid if knots[0]<wl<knots[-1]})
            parts = [((a+b)/2+(b-a)*x/2,(b-a)*w/2) for a,b in zip(edges,edges[1:])]
            wl,r = [np.concatenate(v) for v in zip(*parts)]
            mass = r*np.interp(wl,knots,[0,1,0])
            photons = mass*wl/mass.sum()
            pairs.append([photons@np.interp(wl,grid,t),photons.sum()])
        result.append(pairs)
    return np.array(result)


def limits(result,key):
    raw = result["counts"][key]
    def channel(port):
        a,b = raw["on_means"][key][port]
        c,d = raw["dark_mean"][port]
        return max(a-d,0),b-c
    (a,b),(c,d) = map(channel,"TC")
    return a/(a+d),b/(b+c)


def check(fit,plan,winner):
    boxes = np.array([[float(Fraction(x)) for x in box] for box in fit["fit_boxes"]])
    for score in plan["scores"]:
        p,q = np.array(score["shares"]).T
        diameter = np.max(np.where(np.maximum(p[:,None],p)-np.minimum(q[:,None],q)<=plan["width"],
                                   boxes[:,1,None]-boxes[:,0],0))
        assert abs(diameter-score["diameter_nm"])<=1e-10
    lo,hi = boxes[:,0].min(),boxes[:,1].max()
    grid = np.linspace(lo,hi,501)
    fractions = np.linspace(0,1,501)
    u,v = signals(grid,8)
    feasible = np.ones((len(grid),len(fractions)),dtype=bool)
    for i in (0,1):
        a,b = limits(fit,"line"+str(i))
        rates = u[:,None,i,:]+fractions[None,:,None]*(v-u)[:,None,i,:]
        p = rates[:,:,0]/rates.sum(axis=2)
        feasible &= (p>=a)&(p<=b)
    left,right = integrate(winner,grid,8)
    assert np.max(abs(integrate(winner,grid,4)-[left,right]))<1e-10
    j,k = np.nonzero(feasible)
    rates = left[j]+fractions[k,None]*(right-left)[j]
    share = rates[:,0]/rates[:,1]
    selected = next(row for row in plan["scores"] if row["id"]==winner["id"])
    covered = np.zeros(len(j),dtype=bool)
    for (x,y,a,b),(p,q) in zip(boxes,selected["shares"]):
        covered |= ((grid[j]>=x)&(grid[j]<=y)&(fractions[k]>=a)&(fractions[k]<=b)
                    &(share>=p-1e-12)&(share<=q+1e-12))
    assert len(j) and np.all(covered)
    print("Covered points",len(j))


def follow(fraction,total,seed,new_seed,export=False):
    marker,held = data(fraction,total,seed)
    fit = compare(**marker)
    options = list(candidates())
    request = dict(fit={k:fit[k] for k in ("mixture","marker_nm","fit_boxes")},
                   candidates=options,width=.0005)
    if export:
        print(json.dumps(request))
        raise SystemExit
    plan = rank(**request)
    print(plan["selected"],[x["diameter_nm"] for x in plan["scores"]])
    winner = next(x for x in options if x["id"]==plan["selected"])
    check(fit,plan,winner)
    a,b = integrate(winner,[534.375],8)[:,0]
    numerator,denominator = (1-fraction)*a+fraction*b
    p = numerator/denominator
    rng = np.random.default_rng(new_seed)
    t,c,x,y = map(int,rng.poisson([1e8*p+300,1e8*(1-p)+500,3000,5000]))
    marker["frames"].append(dict(winner,T=t,C=c,split="fit",
                                 dark=dict(id="edge-dark",T=x,C=y,duration_ratio=10)))
    result = compare(**marker)
    a,b = limits(result,winner["id"])
    low,high = result["holdout"][0]["share"]
    span = result["fit_nm"][-1][1]-result["fit_nm"][0][0]
    print(result["fit_nm"],result["status"],b-a,high-low)
    assert a<=p<=b and low<=held<=high and any(x<=534.375<=y for x,y in result["fit_nm"])
    bad = deepcopy(marker)
    bad["frames"][2]["T"] += 1000000
    changed = compare(**bad)
    assert changed["status"]=="holdout_mismatch" and changed["holdout"]==result["holdout"]
    ok = b-a<=plan["width"] and span<=.005 and high-low<=.01 and result["status"]=="not_excluded"
    print("Full pass",ok)
    return marker


if __name__=="__main__":
    follow(.25,1e7,7591,7611,"--export" in sys.argv)
    follow(.75,1e6,7592,7612)
