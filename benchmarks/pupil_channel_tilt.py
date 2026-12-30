"""Normalized common spectral tilt of broad standards, #7 comment 8229854650."""
from fractions import Fraction as F
import json
import sys
import mpmath as mp
import numpy as np

from pupil_channel_band import (KNOTS, average, calibration, capture, comb, counts, ctx, design,
                                observation, read, request, solve)


def moments(plan):
    for j,row in enumerate(plan["coefficients"]):
        for i,x in enumerate(KNOTS):
            peak = F(3) if abs(x)==1 else F(3,2)
            value = np.zeros((2,3))
            for y in KNOTS:
                if abs(x-y)==F(2,3):
                    slope = peak/(x-y)
                    for k in (0,1):
                        value[k] += average(list(map(F,row)),min(x,y),max(x,y),slope,-slope*y,
                                            moment=bool(k),include_area=True)
            assert abs(value[0,0]-1)<1e-14
            yield j,i,value


def main():
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    _,_,point,_,_,_ = request(exact=True)
    with mp.workdps(60):
        shift = comb(plan,point)
        ref = list(moments(plan))
    base = capture(model,plan,10**12)
    del base["cubic"],base["frames"]
    base.update(matched_hats=True,source="independent normalized tilted standards",
                knots=list(map(str,KNOTS)),powers=[list(map(str,point[j:8:2])) for j in (0,1)],
                peak_error=.002)
    for truth in (0,1):
        target = float(F(plan["nominal_contrast"]))+truth*shift
        science = dict(observation(model,target,10**12,10),risk=.005)
        for tilt in (-.001,.001,-.01,.01,-.05,.05):
            rows = []
            for j,i,(u,v) in ref:
                value = u+tilt*v
                rows.append((j,i,value[1:]/value[0]))
            rows.append(("tail",None,[0.,0.]))
            slope = [-abs(tilt),abs(tilt)]
            for budget in (10**8,10**12):
                frames = [dict(r,state=j,hat=i) for r,(j,i,_) in zip(counts(rows,budget,truth),rows)]
                if "--paired" in sys.argv:
                    if truth and tilt==.05:
                        response = dict(id="synthetic low shutter analyzer",anchor_nm=532,scale_nm=24,
                                        tail_nm=690,states=["+Q","-Q"],maximum=.05)
                        cal = dict(base,frames=frames,slope=slope,shared_slope=True,panels=256)
                        print(json.dumps(dict(calibration=dict(cal,response=response),
                                              science=dict(science,response=response),
                                              stable_transfer=True,frame_risk=.005,risk=.015)))
                    continue
                for method,config in (("omit",{}),("independent",dict(slope=slope)),
                                      ("common128",dict(slope=slope,shared_slope=True)),
                                      ("common256",dict(slope=slope,shared_slope=True,panels=256))):
                    fit = solve(**base,frames=frames,**config)
                    row = dict(comb=truth,tilt=tilt,budget=budget,method=method,status=fit["status"])
                    if fit["status"]=="outer_only":
                        error = fit["contrast_error"]
                        lo,hi = read(**science,contrast_error=error)["power_W"]
                        row.update(error=error,power_W=[lo,hi],negative=hi<0,passes=lo>0 and hi-lo<1e-4,
                                   covers=lo<=model["nominal_W"][0] and model["nominal_W"][1]<=hi,
                                   encloses=error[0]<=truth*shift<=error[1])
                        if "slope_hull" in fit:
                            a,b = fit["slope_hull"]
                            row.update(hull=[a,b],retained=fit["retained"],contains=a<=tilt<=b)
                    print(json.dumps(row),flush=True)


if __name__=="__main__":
    main()
