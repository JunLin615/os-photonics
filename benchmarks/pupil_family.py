"""Unknown power mixture, #7 comment 8225641711."""
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.pupil_marker import compare,solve
from pupil_center import generate,detector,line,oracle
from pupil_line import sample,grid,curves,offsets


second = [-.14,0,.06]


def signals(centers,n):
    x,w = np.polynomial.legendre.leggauss(n)
    shapes = []
    for profile in (offsets,second):
        rows = []
        for center in centers:
            knots = center+np.array(profile)
            edges = sorted(set(knots)|{wl for wl in grid if knots[0]<wl<knots[-1]})
            parts = [((a+b)/2+(b-a)*x/2,(b-a)*w/2) for a,b in zip(edges,edges[1:])]
            wl,r = [np.concatenate(v) for v in zip(*parts)]
            mass = r*np.interp(wl,knots,[0,1,0])
            photons = mass*wl/mass.sum()
            rows.append([[photons@np.interp(wl,grid,c) for c in (curve,1-np.array(curve))]
                         for curve in curves])
        shapes.append(rows)
    return np.array(shapes)


def data(fraction,total,seed):
    marker = sample()
    marker.pop("profile")
    marker["mixture"] = dict(first=dict(offsets_nm=offsets,heights=[0,1,0]),
                             second=dict(offsets_nm=second,heights=[0,1,0]),
                             tolerance_nm=1e-6,fraction=[0,1])
    rng = np.random.default_rng(seed)
    a,b = signals([534.375],8)[:,0]
    rates = (1-fraction)*a+fraction*b
    p = rates[:,0]/rates.sum(axis=1)
    for i,row in enumerate(marker["frames"]):
        t,c,x,y = map(int,rng.poisson([total*p[i]+300,total*(1-p[i])+500,3000,5000]))
        row.update(T=t,C=c)
        row["dark"].update(T=x,C=y)
    return marker,p[-1]


def check(marker,result,centers,rates,fraction):
    # Brightness exists iff each lower net count divided by its
    # rate does not exceed the other upper count divided by its rate.
    lo,hi = np.zeros_like(centers),np.ones_like(centers)
    for i,row in enumerate(marker["frames"]):
        key = row["id"]
        raw = result["counts"][key]
        net = []
        for port in "TC":
            a,b = raw["on_means"][key][port]
            c,d = raw["dark_mean"][port]
            net.append((max(a-d,0),b-c))
        for j in (0,1):
            u,v = net[j][0]*rates[:,:,i,1-j]-net[1-j][1]*rates[:,:,i,j]
            slope = v-u
            lo[(slope==0)&(u>0)] = 2
            cut = np.divide(-u,slope,out=np.zeros_like(u),where=slope!=0)
            lo = np.where(slope<0,np.maximum(lo,cut),lo)
            hi = np.where(slope>0,np.minimum(hi,cut),hi)
        if i:
            name = "fit_nm" if i==1 else "joint_nm"
            inside = np.zeros_like(centers,dtype=bool)
            for a,b in result["inner_"+name]:
                inside |= (float(Fraction(a))<=centers)&(centers<=float(Fraction(b)))
            outer = np.any([(a<=centers)&(centers<=b) for a,b in result[name]],axis=0)
            assert np.all((lo>hi)|outer) and np.all(~inside|(lo<=hi))
            assert lo[875]<=fraction<=hi[875]
            if i==1:
                a,b = result["fit_fraction"]
                assert a<=lo[lo<=hi].min() and b>=hi[lo<=hi].max()


if __name__=="__main__":
    case,_,main,guard = generate(np.random.default_rng(7527),.004,32,detector)
    spec = case["spectrometer"]
    del spec["photon_anchor_nm"]
    spec["source_interval_nm"] = [531.5,532.5]
    case.update(marker_minus_center_nm=[1.995,2.005],independent_marker=True)
    centers = np.linspace(533.5,534.5,1001)
    rates = signals(centers,8)
    assert np.max(abs(rates-signals(centers,4)))<=1e-10
    residual = .996*oracle(16,5,.375)+.004*line(690,8)
    for fraction,total,seed in ((.25,1e7,7591),(.75,1e6,7592)):
        marker,held = data(fraction,total,seed)
        case.update(marker=marker)
        if "--export" in sys.argv:
            print(json.dumps(case))
            break
        audit = compare(**marker)
        check(marker,audit,centers,rates,fraction)
        print(total,audit["fit_nm"],audit["fit_fraction"],audit["holdout"],audit["status"])
        fixed = dict(marker)
        fixed.pop("mixture")
        print("Forced A",compare(**fixed,profile=sample()["profile"])["status"])
        a,b = audit["holdout"][0]["share"]
        assert a<=held<=b
        ok = sum(b-a for a,b in audit["fit_nm"])<=.005 and b-a<=.01 and audit["status"]=="not_excluded"
        print("Marker",ok,flush=True)
        result = solve(**case)
        print(result["status"],result["residual_W"],result["matched"])
        if result["matched"]:
            witness = result["joint_witness"]
            loc = float(Fraction(witness["marker_nm"]))
            f = float(Fraction(witness["second_fraction"]))
            u,v = signals([loc],8)[:,0]
            for row,pair in zip(marker["frames"],(1-f)*u+f*v):
                k = row["id"]
                record = audit["counts"][k]
                lower,upper = 0.,np.inf
                for port,rate in zip("TC",pair):
                    a,b = record["on_means"][k][port]
                    c,d = record["dark_mean"][port]
                    lower,upper = max(lower,(a-d)/rate),min(upper,(b-c)/rate)
                assert lower<=upper+1e-8
        assert result["residual_W"][0]<=residual<=result["residual_W"][1]
        for row,key,x,width in zip(result["holdout"],("ratio","share"),(guard,main),(.003,.05)):
            a,b = row[key]
            print(key,a,b)
            assert a<=x<=b
            ok &= b-a<=width
        print("Full pass",ok and result["status"]=="below",flush=True)
