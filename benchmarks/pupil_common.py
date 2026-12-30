"""Shared spectrum after holdouts, #7 comment 8227947103."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_common import Study
from pupil_attenuation import design, request, capture, integrate, verify
from pupil_meter_lines import references, net
from pupil_extrema import inequalities, linprog


def system(data,rays,model,args,base,d,c):
    z,w,m,r = rays
    x = z/24
    adjusted = (z,w*(1+d*x+c*x*x)/(1+.012*x-.025*x*x),m,r)
    cuts = inequalities(data["meter"],base["spectrum"],adjusted,0)
    rates = integrate(adjusted,model)
    num,den = rates[:,0]-rates[:,1],rates.sum(axis=1)
    odds = [np.sqrt(float(F(e["odds_squared"]))) for e in base["swap"]["joint_odds_endpoints"]]
    contrasts = [(o-1)/(o+1)/k for o in odds for k in args["swap"]["visibility"]]
    extra = [num-max(contrasts)*den,min(contrasts)*den-num]
    cuts = np.vstack([cuts,extra])
    weights = np.array(args["analyzer"]["response_W"])
    return num,den,cuts,weights


def check(data,cal,rays,model,args,result):
    base = result["prediction"]
    anchor = base["spectrum"]["witness"]
    d,c,a = [float(F(anchor[key])) for key in ("slope","curvature","amplitude")]
    for row in cal["frames"]:
        x = row["x"]
        l,h = net(base["spectrum"]["calibration"],row["id"],"T")
        u,v = net(base["spectrum"]["calibration"],row["id"],"C")
        assert l/v-1e-12<=a*(1+d*x+c*x*x)<=h/u+1e-12
    verify(args["swap"],base["swap"])
    num,den,cuts,weights = system(data,rays,model,args,base,d,c)
    endpoints = []
    for i,sign in enumerate((1,-1)):
        lp = linprog(sign*weights,A_ub=cuts,b_ub=np.zeros(len(cuts)),A_eq=np.ones((1,9)),b_eq=[1],
                     options={"primal_feasibility_tolerance":1e-10})
        if result["status"]!="witnessed":
            assert lp.status==2
            continue
        edge = result["joint_at_witness"][i]
        point = np.array([float(F(x)) for x in edge["powers"]])
        value = float(F(edge["residual_W"]))
        assert lp.success and abs(lp.fun-sign*value)<1e-10
        assert max(cuts@point)<1e-12 and abs(weights@point-value)<1e-12
        endpoints.append(value)
        record = edge["swap"]
        g = np.sqrt(float(F(record["gain_squared"])))
        v = float(F(record["visibility"]))
        q = (point@num)/(point@den)
        assert abs(q-float(F(record["contrast"])))<1e-12
        for frame in args["swap"]["frames"]:
            key = frame["id"]
            trace = record["replay"][key]
            drift,ref = [float(F(trace[k])) for k in ("drift","reference")]
            ratio = g*drift*((1+v*q)/(1-v*q))**frame["sign"]
            for port,count in zip("TC",(ratio*ref,ref)):
                l,h = net(base["swap"],key,port)
                assert l-.001<=count<=h+.001
        for key,row in edge["replay"].items():
            p,b = [float(F(row[k])) for k in ("share","brightness")]
            for port,count in zip("TC",(p*b,(1-p)*b)):
                l,h = net(base["spectrum"],key,port)
                assert l-.001<=count<=h+.001
    return endpoints


def cases(study_type,controls=True,include_truth=False):
    data,rays,point,_,held,guard = request()
    weights = data["optics"]["response_W"]["low"]
    inputs = dict(slope=.012,curvature=-.025,response_W=weights,outside_totals=["46/75"])
    template = dict(inputs,offsets_nm=[-24,-8,8,24],scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]])
    reference = sum(point@integrate(rays,design(**template,floor=1)))
    for fixed,cal in ((True,data["calibration"]),(False,references())):
        setup = dict(meter=data["meter"],calibration=cal)
        study = study_type(**setup)
        for j,floor in enumerate((1,0)):
            model = design(**template,floor=floor)
            a,b = point@integrate(rays,model)
            for k,drift in enumerate((1,1.00004)):
                for negative in ((False,True) if controls else (False,)):
                    diff = (a+b)*.05 if negative else a-b
                    case,shares = capture(11100+10*j+k,10**12,drift,a+b,reference,diff,model)
                    del case["photon_total"],case["scale_per_W"]
                    args = dict(analyzer=dict(inputs,floor=floor),swap=case,
                                common_distribution=True,common_response=True)
                    if "--export" in sys.argv:
                        if not fixed and not floor and k:
                            print(json.dumps(dict(setup,**args)))
                            raise SystemExit
                        continue
                    item = study,data,cal,rays,model,args,fixed,floor,drift,negative,weights@point
                    yield item+(held,guard,shares) if include_truth else item


if __name__=="__main__":
    for study,data,cal,rays,model,args,fixed,floor,drift,negative,truth in cases(Study):
        result = study.joint(**args)
        limits = check(data,cal,rays,model,args,result)
        print(fixed,floor,drift,negative,result["status"],limits,flush=True)
        if negative:
            assert result["status"]=="common_mismatch"
        elif fixed:
            assert limits[0]<=truth<=limits[1]
