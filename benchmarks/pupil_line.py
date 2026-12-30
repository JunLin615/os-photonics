"""Asymmetric finite marker, #7 comment 8225431209."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.pupil_marker import compare,solve
from pupil_center import generate,detector,line,oracle
from pupil_transfer import draw


grid = [533.35,534,534.375,534.7]
offsets = [-.08,0,.14]
curves = [[.9,.65,.2,.85],[.1,.4,.7,.95],[.9,.65,.45,.3]]


def shares(centers,n):
    x,w = np.polynomial.legendre.leggauss(n)
    output = []
    for center in centers:
        knots = center+np.array(offsets)
        edges = sorted(set(knots)|{wl for wl in grid if knots[0]<wl<knots[-1]})
        parts = [((a+b)/2+(b-a)*x/2,(b-a)*w/2) for a,b in zip(edges,edges[1:])]
        wl,r = [np.concatenate(v) for v in zip(*parts)]
        mass = wl*r*np.interp(wl,knots,[0,1,0])
        output.append([mass@np.interp(wl,grid,curve)/mass.sum() for curve in curves])
    return np.array(output)


def sample():
    rng = np.random.default_rng(7559)
    frames = []
    for i,(p,curve) in enumerate(zip(shares([534.375],8)[0],curves)):
        table = [[wl,[x,x],[round(1-x,2)]*2] for wl,x in zip(grid,curve)]
        frames.append(dict(draw(rng,"line"+str(i),p,1-p),table=table,gain_ratio=[1,1],
                           split="holdout" if i==2 else "fit"))
    return dict(source="synthetic asymmetric line",kind="synthetic",risk=.01,frames=frames,
                stationary_line=True,independent_poisson=True,simultaneous=True,
                unsaturated=True,stable_dark=True,marker_nm=[533.5,534.5],
                profile=dict(offsets_nm=offsets,heights=[0,1,0],tolerance_nm=1e-6))


if __name__=="__main__":
    marker = sample()
    case,_,main,guard = generate(np.random.default_rng(7527),.004,32,detector)
    spec = case["spectrometer"]
    del spec["photon_anchor_nm"]
    spec["source_interval_nm"] = [531.5,532.5]
    case.update(marker=marker,marker_minus_center_nm=[1.995,2.005],independent_marker=True)
    if "--export" in sys.argv:
        print(json.dumps(case))
        raise SystemExit
    audit = compare(**marker)
    print(audit["status"],audit["fit_nm"],audit["inner_fit_nm"],audit["holdout"],flush=True)
    print("Zero width",compare(**dict(marker,profile=None))["status"],flush=True)
    centers = np.linspace(533.5,534.5,1001)
    p = shares(centers,8)
    assert np.max(abs(p-shares(centers,4)))<=1e-10
    feasible = np.ones_like(centers,dtype=bool)
    for i,row in enumerate(marker["frames"]):
        key = row["id"]
        record = audit["counts"][key]
        lower,upper = np.zeros_like(centers),np.full_like(centers,np.inf)
        for port,rate in zip("TC",(p[:,i],1-p[:,i])):
            a,b = record["on_means"][key][port]
            c,d = record["dark_mean"][port]
            lower = np.maximum(lower,(a-d)/rate)
            upper = np.minimum(upper,(b-c)/rate)
        feasible &= lower<=upper
        if i:
            name = "fit_nm" if i==1 else "joint_nm"
            outer = np.any([(a<=centers)&(centers<=b) for a,b in audit[name]],axis=0)
            inner = np.any([(float(Fraction(a))<=centers)&(centers<=float(Fraction(b)))
                            for a,b in audit["inner_"+name]],axis=0)
            assert np.all(~feasible|outer) and np.all(~inner|feasible)
    assert feasible[875] and centers[875]==534.375
    assert sum(b-a for a,b in audit["fit_nm"])<=.005
    a,b = audit["holdout"][0]["share"]
    assert a<=p[875,2]<=b and b-a<=.01 and audit["status"]=="not_excluded"
    result = solve(**case)
    print(result["status"],result.get("residual_W"),result.get("matched"),flush=True)
    residual = .996*oracle(16,5,.375)+.004*line(690,8)
    assert result["residual_W"][0]<=residual<=result["residual_W"][1]
    ok = result["status"]=="below"
    for row,key,x,width in zip(result["branches"][0]["holdout"],("ratio","share"),(guard,main),(.003,.05)):
        a,b = row[key]
        print(key,a,b)
        assert a<=x<=b
        ok &= b-a<=width
    print("Full pass",ok)
