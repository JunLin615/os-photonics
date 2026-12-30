"""Challenge nonpositive leakage after #1143, #7 comment 8224955078."""
import json
from fractions import Fraction
from pathlib import Path
import sys
from math import atan2,degrees
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_joint import solve,_shares
from os_photonics.pupil_spectrometer import _photons
from os_photonics.analyzer_state import _axis
from os_photonics.analyzer_swap import _Dark
from os_photonics.pupil_decision import rank
from os_photonics.pupil_budget import _span
from pupil_transfer import spectrum,analyzer,draw,offsets


def means(curve,axis):
    select = analyzer(-36+degrees(atan2(axis[1],axis[0]))/2)
    t,c = .014*690/532*.08,.014*690/532*.7
    for wl,m,q,j,y in spectrum(16):
        scale = (curve[j]*(1-y)+curve[j+1]*y)*wl*m*.986/532
        t += scale*select(q)
        c += scale*(1-select(q))
    return t,c


def forecast(audit,outside,nominal=True):
    bounds = _shares(audit["alignment"]["absolute_deg"],[Fraction(".975"),Fraction(".985")],Fraction("1e-11"))
    variants = []
    calibration = {}
    for reverse in (False,True):
        for i in range(4):
            curve = [.9 if (i==j)!=reverse else .1 for j in range(4)]
            photon = _photons(list(map(Fraction,offsets)),[Fraction(str(x)) for x in curve],Fraction(532))
            power = [p for p in photon for _ in (0,1)]
            for axis in ([1,0,0],[0,1,0],[.6,.8,0],[.6,-.8,0]):
                lower,upper = bounds(_axis(axis),[_axis(a) for a in audit["mixture_axes"]]*4)
                T = [_span([p*x,p*y]) for p,x,y in zip(power,lower,upper)]
                C = [_span([p*(1-y),p*(1-x)]) for p,x,y in zip(power,lower,upper)]
                key = str(len(variants))
                variants.append(dict(id=key,T=T+[outside[b][0] for b in audit["bands"][1:]],
                                     C=C+[outside[b][1] for b in audit["bands"][1:]]))
                calibration[key] = curve,axis
                if nominal:
                    t,c = means(curve,axis)
                    variants[-1]["nominal"] = float(t/(t+c))
                    calibration[key] = curve,axis,t,c
    return variants,calibration


def verify(result,variants,trials,side=0):
    v = np.array([[float(Fraction(x)) for x in row] for row in result["spectrum"]["fit_vertices"]])
    r = np.array(result["vertex_residual_W"])[:,side]*(1-2*side)
    for candidate,trial in zip(variants,trials):
        for i,expected in enumerate(trial["adverse_share"]):
            sign = 1-2*i
            t = v@np.array(candidate["T"])[:,i]
            c = v@np.array(candidate["C"])[:,1-i]
            # Charnes-Cooper variables, normalized by the future total.
            fit = linprog(sign*t,A_eq=[t+c],b_eq=[1],A_ub=[1e5*r],b_ub=[0],
                          options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
            assert fit.success and abs(sign*fit.fun-expected)<1e-8


if __name__=="__main__":
    report = json.loads(Path(sys.argv[1]).read_text())
    result,case = report["result"],report["request"]
    frames = case["spectrometer"]["frames"]
    outside = frames[0]["outside_nm"]
    variants,calibration = forecast(result["spectrum"],outside)
    ranked = rank(result=result,adverse="nonpositive",candidates=variants)
    best = ranked["best"]
    print(best,flush=True)
    verify(result,variants,ranked["trials"])
    curve,axis,t,c = calibration[best["id"]]
    row = draw(np.random.default_rng(7495),"challenge",t,c)
    blocked = _Dark(row["dark"],1,.01)
    a,b = _span(blocked.probability(blocked.add(row)))
    print(curve,axis,row,a,b,flush=True)
    lo,hi = best["adverse_share"]
    print("Decision target",best["gap"]>.003 and (b<lo or a>hi),flush=True)
    efficiency = [[x,x] for x in curve]
    row.update(split="fit",analyzer_quv=axis,gain_ratio=[1,1],efficiency_T=efficiency,
               efficiency_C=efficiency,outside_nm=outside)
    frames.append(row)
    amended = solve(**case)
    print(amended["status"],amended.get("residual_W"),amended["spectrum"]["status"],flush=True)
