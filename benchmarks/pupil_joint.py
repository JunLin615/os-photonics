"""Two visible tails with independent guard, #7 comment 8224275331."""
import argparse
from copy import deepcopy
import json
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_joint import solve, compare
from pupil_analyzer import matrix
from pupil_wings import inputs, filters, offsets, samples, oracle, simulate


outside = {"blue":(480,.6,.1),"red":(690,.08,.7)}


def draw(rng,key,t,c):
    T,C,a,b = map(int,rng.poisson([1e7*t+300,1e7*c+500,3000,5000]))
    return dict(id=key,T=T,C=C,dark=dict(id="off"+key,T=a,C=b,duration_ratio=10))


def generate(rng,name,analyze=lambda q:(1+q)/2,fraction=.02):
    wl,left,right = outside[name]
    frames,_ = simulate(-1)
    for k,(row,curve) in enumerate(zip(frames,filters)):
        t,c = fraction*wl*left/532,fraction*wl*right/532
        for w,m,q,i,y in samples(16,-1):
            eff = curve[i]*(1-y)+curve[i+1]*y
            t += (1-fraction)*m*w/532*(eff if k<4 else eff*analyze(q))
            c += (1-fraction)*m*w/532*(1-eff if k<4 else eff*(1-analyze(q)))
        row.update(draw(rng,str(k),t,c))
        row["outside_nm"] = {band:[[.99*w*x,1.01*w*x] for x in (a,b)]
                             for band,(w,a,b) in outside.items()}
    frames[-1]["split"] = "holdout"
    meta = dict(kind="synthetic",independent_poisson=True,simultaneous=True,unsaturated=True)
    spec = dict(meta,source="visible tails",frames=frames,photon_anchor_nm=532,
                mixture_axes=[[1,0,0],[-1,0,0]],offsets_nm=offsets,fixed_shape=True)
    rows = []
    for k,response in enumerate(([.0005,.8,0],[.0005,0,.7],[.0005,.3,.5])):
        ratio = (1-fraction)*response[0]+fraction*response[1 if name=="blue" else 2]
        rows.append(dict(draw(rng,"g"+str(k),ratio,1),split="fit" if k<2 else "holdout",
                         signal=[[.98*x,1.02*x] for x in response],reference=[[.99,1.01]]*3))
    guard = dict(meta,source="guard",bands=["core","blue","red"],frames=rows,fixed_distribution=True)
    case = dict(inputs,spectrometer=spec,guard=guard,guard_risk=.01,same_distribution=True,
                bands_nm=dict(blue=[479,481],red=[689,691]),band_panels=8)
    return case,t/(t+c),ratio


def coefficients(row):
    # Numerical integration of eight pure normalized hats in physical wavelength.
    x,w = np.polynomial.legendre.leggauss(5)
    response = np.zeros((2,10,2))
    for i in range(3):
        for s,r in zip((x+1)/2,w/2):
            wl = 532+offsets[i]+16*s
            for j,h in ((i,1-s),(i+1,s)):
                for port,key in enumerate(("efficiency_T","efficiency_C")):
                    eff = np.asarray(row[key])
                    value = ((1-s)*eff[i]+s*eff[i+1])*r*h*wl*(2 if j in (0,3) else 1)
                    for q in range(2):
                        if "analyzer_quv" not in row or port==q:
                            response[port,2*j+q] += value
    response[:,8:] = np.asarray(list(row["outside_nm"].values())).transpose(1,0,2)
    return response/532


def lp(case,audit):
    inequalities = []
    for instrument,result in (("guard",audit["guard"]),("spectrometer",audit)):
        for row in case[instrument]["frames"][:-1]:
            key = row["id"]
            raw = result["counts"][key]
            def net(port):
                a,b = raw["on_means"][key][port]
                c,d = raw["dark_mean"][port]
                return max(0,a-d),b-c
            (a,b),(c,d) = net("T"),net("C")
            if instrument=="guard":
                t,r = (np.asarray([v[0]]*8+v[1:]) for v in (row["signal"],row["reference"]))
            else:
                t,r = coefficients(row)
            inequalities.extend((t[:,0]-b/c*r[:,1],a/d*r[:,0]-t[:,1]))
    for objective,bounds in zip(([1]*8+[0,0],[0]*8+[1,0],[0]*9+[1]),audit["band_fractions"]):
        for sign,endpoint in zip((1,-1),bounds):
            result = linprog(sign*np.asarray(objective),A_ub=inequalities,b_ub=np.zeros(len(inequalities)),
                             A_eq=np.ones((1,10)),b_eq=[1],options={"primal_feasibility_tolerance":1e-10})
            assert result.success and abs(sign*result.fun-endpoint)<1e-8


def line(wl,n):
    x,w = np.polynomial.legendre.leggauss(n)
    value = 0.
    for i,a in zip(x,w):
        for j,b in zip(x,w):
            h = (.735+.001*i)**2+(.001*j)**2
            value += a*b*sum(matrix(wl,1,h,p) for p in ("s","p"))/8
    return .95*(value-.04)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--export",choices=outside)
    export = parser.parse_args().export
    rng = np.random.default_rng(7411)
    cases = {name:generate(rng,name) for name in outside}
    if export:
        print(json.dumps(cases[export][0]))
        raise SystemExit
    core = oracle(16,5)[1]
    assert abs(core-oracle(8,3)[1])<1e-10
    for name,(case,share,ratio) in cases.items():
        wl = outside[name][0]
        truth = .98*core+.02*line(wl,8)
        assert abs(line(wl,8)-line(wl,4))<1e-10
        result = solve(**case)
        audit = result["spectrum"]
        print(name,truth,result.get("residual_W"),result["status"],share,ratio,audit.get("holdout"),
              audit.get("band_fractions"),len(audit.get("fit_vertices",[])),flush=True)
        lp(case,audit)
        lo,hi = result["residual_W"]
        assert audit["status"]=="not_excluded" and lo<=truth<=hi
        for x,(a,b) in zip((.98,.02*(name=="blue"),.02*(name=="red")),audit["band_fractions"]):
            assert a<=x<=b
        for held,key,x,width in zip(audit["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
            a,b = held[key]
            assert a<=x<=b and b-a<=width
        for instrument in ("spectrometer","guard"):
            changed = deepcopy(case)
            changed[instrument]["frames"][-1]["T"] += 1000000
            bad = compare(spectrometer=changed["spectrometer"],guard=changed["guard"],
                          same_distribution=True,main_risk=.02,guard_risk=.01)
            assert bad["status"]=="holdout_mismatch" and bad["fit_vertices"]==audit["fit_vertices"]
        assert result["status"]==("below" if truth<0 else "above")
