"""Fit-only detector and power envelope, #7 comment 8227873933."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_conditioned import Study
from pupil_attenuation import design, request, capture, integrate, verify
from pupil_meter_lines import references


def independent(rays,fit,model,weights,transfer):
    z,w,m,d = rays
    powers = np.array([list(map(float,p)) for p in fit.vertices])
    total,defect = [],[]
    for _,b,c in fit.fit["calibration"]["fit_vertices"]:
        x = z/24
        factor = (1+float(F(b))*x+float(F(c))*x*x)/(1+.012*x-.025*x*x)
        rates = integrate((z,w*factor,m,d),model)
        total.extend(powers@rates.sum(axis=1))
        defect.extend(powers@((rates[:,0]-rates[:,1])/float(F(model["scale_per_W"]))-weights))
    for key,values in (("photon_total",total),("defect_W",defect)):
        assert np.max(abs(np.array(transfer[key])-[min(values),max(values)]))<1e-12


if __name__=="__main__":
    data,rays,point,_,held,guard = request()
    weights = data["optics"]["response_W"]["low"]
    truth = weights@point
    inputs = dict(slope=.012,curvature=-.025,response_W=weights,outside_totals=["46/75"])
    template = dict(inputs,offsets_nm=[-24,-8,8,24],scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]])
    reference = sum(point@integrate(rays,design(**template,floor=1)))
    for fixed,cal in ((True,data["calibration"]),(False,references())):
        setup = dict(meter=data["meter"],calibration=cal)
        fit = Study(**setup)
        for j,floor in enumerate((1,0)):
            model = design(**template,floor=floor)
            a,b = point@integrate(rays,model)
            for i,budget in enumerate((10**8,10**10,10**12)):
                for k,drift in enumerate((1,1.00004)):
                    case,shares = capture(10900+100*i+10*j+k,budget,drift,a+b,reference,a-b,model)
                    del case["photon_total"],case["scale_per_W"]
                    args = dict(analyzer=dict(inputs,floor=floor),swap=case,
                                common_distribution=True,common_response=True)
                    if "--export" in sys.argv:
                        if not fixed and not floor and i==2 and k:
                            print(json.dumps(dict(setup,**args)))
                            raise SystemExit
                        continue
                    result = fit.assess(**args)
                    transfer = result["transfer"]
                    if not i and not k:
                        independent(rays,fit,model,weights,transfer)
                        print(fixed,floor,len(fit.vertices),transfer["photon_total"],transfer["defect_W"])
                    assert result["combined_risk"]==.04
                    assert transfer["photon_total"][0]<=a+b<=transfer["photon_total"][1]
                    swap = result["swap"]
                    verify(case,swap)
                    lo,hi = swap["residual_W"]
                    assert lo<=truth<=hi
                    ok = result["status"]=="above" and hi-lo<1e-4
                    for row,target in zip(swap["holdout"],shares):
                        x,y = row["share"]
                        assert x<=target<=y and y-x<=.01
                    for row,target in ((fit.fit["holdout"][0]["share"],held),
                                       (fit.fit["guard_holdout"][0]["ratio"],guard),
                                       (fit.fit["calibration"]["holdout"][0]["ratio"],.7998)):
                        assert row[0]<=target<=row[1]
                    print(fixed,floor,budget,drift,lo,hi,ok,flush=True)
