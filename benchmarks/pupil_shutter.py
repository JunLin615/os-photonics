"""Power after pilot registration, #7 comment 8227554331."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_shutter import Study
from pupil_extrema import generate, references, narrow, inequalities, linprog
from pupil_meter_lines import quadrature, independent, solve
from pupil_shutters import columns
from pupil_fiducial import study, reference


def request(*,exact=False):
    rays = quadrature()
    core = np.array([5/28,1/14,0,.25,.25,0,1/14,5/28])
    meter,held,guard = generate(rays,independent(16,5),core,.002,7742)
    cal = dict(references(),slope=[.012]*2,curvature=[-.025]*2,amplitude=[.8]*2)
    from pupil_extrema import optical
    meter["outside"]["lines"]["red"]["response_W"] = optical(0,"p",12)
    original = solve(meter=meter,calibration=cal,joint_extrema=True)
    witness = original["joint_at_witness"][1]
    point = list(map(F,witness["powers"])) if exact else np.array([float(F(x)) for x in witness["powers"]])
    cuts = inequalities(meter,original,rays,0)
    del meter["response_W"],meter["outside"]["lines"]["red"]["response_W"]
    table = {}
    for name,left in (("low",True),("high",False)):
        vectors = np.array([np.r_[row[:8],row[9]] for n in (8,12) for row in columns(n,left)])
        assert np.max(np.ptp(vectors,axis=0))<1e-9
        table[name] = vectors[-1].tolist()
    optics = dict(source="synthetic registered #1281 characteristic and scattering matrices",
                  kind="numerical",error_W=1e-9,response_W=table,period_u=.001,blocked_u=.00005)
    return dict(meter=meter,calibration=cal,optics=optics),rays,point,cuts,held,guard


if __name__=="__main__":
    data,rays,point,cuts,held,guard = request()
    common = dict(common_geometry=True,common_distribution=True)
    if "--export" in sys.argv:
        print(json.dumps(dict(data,**common,registration=dict(study(),fiducial=reference(-25,1000000,9902,0)))))
        raise SystemExit
    run = Study(**data)
    control = run.assess(**common,registration=study())
    print("without marker",control["status"],control["residual_W"],flush=True)
    for name,fit in control["options"].items():
        weights = np.array(data["optics"]["response_W"][name])
        for sign,edge in zip((1,-1),fit["joint_at_witness"]):
            narrow(rays,data["meter"],dict(fit,witness=dict(fit["witness"],**edge)))
            lp = linprog(sign*weights,A_ub=cuts,b_ub=np.zeros(len(cuts)),A_eq=np.ones((1,9)),b_eq=[1],
                         options={"primal_feasibility_tolerance":1e-10})
            assert lp.success and abs(lp.fun-sign*float(F(edge["residual_W"])))<1e-10
        for interval,value in ((fit["holdout"][0]["share"],held),(fit["guard_holdout"][0]["ratio"],guard),
                               (fit["calibration"]["holdout"][0]["ratio"],.7998)):
            assert interval[0]<=value<=interval[1], (interval,value)
        print(name,weights@point,fit["residual_W"],[float(F(row["residual_W"])) for row in fit["joint_at_witness"]])
    for i,(name,s) in enumerate((("low",-25),("high",25))):
        truth = data["optics"]["response_W"][name]@point
        for level in (10000,1000000):
            for error in (0,10,25):
                pilot = dict(study(),fiducial=reference(s,level,9902+i,error))
                result = run.assess(**common,registration=pilot)
                a,b = result["residual_W"]
                assert name in result["options"] and a<=truth<=b
                assert result["combined_risk"]==.05
                decision = result["status"]==("above" if truth>0 else "below")
                print(name,level,error,result["status"],b-a,decision and b-a<1e-4,flush=True)
