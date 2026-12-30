"""Independent moment measurement risks, #7 comment 8228957844."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.optimize import linprog

from os_photonics.pupil_moments import _moment
from os_photonics.pupil_moment_counts import solve
from pupil_gauge_enclosure import prepare, enclose, ball, ctx


def calibration():
    _,point,_,grid,studies,multipliers = prepare()
    nominal,_,bounds = enclose(point,grid,studies,192)
    assert nominal>ball("0.00001280680") and nominal<ball("0.00001280682")
    assert bounds[-1]<ball("0.000002274")
    knots = [F(-1),F(-1,3),F(1,3),F(1)]
    moments = [sum(p*_moment(knots,i,k) for i,p in enumerate(point[j:8:2]))
               for j in (0,1) for k in range(4)]
    return dict(source="synthetic six standards, low shutter, 1 W, fixed 690 nm tail, 5% common modulation",
                nominal_W=[.00001280680,.00001280682],residual_W=.000002274,
                multipliers_W=multipliers,moments=list(map(str,moments)))


def capture(model,level,ppm):
    rng = np.random.default_rng(13720+int(np.log10(level)))
    frames = []
    for i,v in enumerate(model["moments"]):
        m = float(F(v))
        t,c,a,b = map(int,rng.poisson([level*(1+m)/2+300,level*(1-m)/2+500,3000,5000]))
        frames.append(dict(id="m"+str(i),state=i//4,order=i%4,T=t,C=c,
                           gain=[1-ppm*1e-6,1+ppm*1e-6],
                           dark=dict(id="blocked"+str(i),T=a,C=b,duration_ratio=10)))
    return dict(source="synthetic balanced independent reference",kind="synthetic",risk=.01,
                frames=frames,independent_response=True,balanced_kernel=True,stationary=True,
                stable_dark=True,simultaneous=True,independent_poisson=True,unsaturated=True,model=model)


def check(result):
    model = result["model"]
    y = np.array([float(F(x)) for x in model["multipliers_W"]])
    ref = np.array([float(F(x)) for x in model["moments"]])
    for x,(a,b) in zip(ref,result["observed"]):
        assert a<=x<=b
    eye = np.eye(8)
    eq = eye[0]+eye[4]
    cuts = [sign*eye[i]-eye[4*(i//4)] for i in range(8) if i%4 for sign in (1,-1)]
    for i,sign in enumerate((1,-1)):
        lp = linprog(sign*y,A_ub=cuts,b_ub=np.zeros(len(cuts)),A_eq=[eq],b_eq=[eq@ref],
                     bounds=result["observed"],options={"primal_feasibility_tolerance":1e-10})
        assert lp.success
        bound = model["nominal_W"][i]+sign*(lp.fun-model["residual_W"])-y@ref
        assert abs(bound-result["power_W"][i])<1e-12


if __name__=="__main__":
    with ctx.workprec(112):
        model = calibration()
    if "--export" not in sys.argv:
        ideal = np.array(model["nominal_W"])+np.array([-1,1])*model["residual_W"]
        print("ideal moments",ideal.tolist())
    for level in (10**6,10**8,10**10,10**12):
        for ppm in (0,10):
            args = capture(model,level,ppm)
            if "--export" in sys.argv:
                if ppm and level==10**12:
                    print(json.dumps(args))
                continue
            result = solve(**args)
            check(result)
            lo,hi = result["power_W"]
            print(level,ppm,lo,hi,lo>0 and hi-lo<1e-4)
