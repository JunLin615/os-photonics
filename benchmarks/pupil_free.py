"""Unknown core knot powers, #7 comment 8226412880."""
import json
import sys
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_standard import solve
from pupil_curve import references,measure,quadrature,independent,replay,witness,net


def intensities(rays,seed):
    z,w,_,_ = rays
    x = z/24
    mass = np.interp(z,[-24,-8,8,24],[1/32,1/64,1/64,1/32])
    photons = w*(1+.012*x-.025*x*x)*mass
    rng = np.random.default_rng(seed)
    rows = []
    for k in (1,2,3):
        p = photons@((1+.98*x**k)/2)/photons.sum()
        t,c,a,b = map(int,rng.poisson([1e9*p+300,1e9*(1-p)+500,3000,5000]))
        rows.append(dict(id="i"+str(k),split="fit",T=t,C=c,
                         dark=dict(id="di"+str(k),T=a,C=b,duration_ratio=10),
                         visibility=[.9799,.9801],component="I",order=k))
    return rows


def check(rays,meter,result):
    z,w,_,_ = rays
    x = z/24
    density = np.array([np.interp(z,meter["offsets_nm"],row/[8,16,16,8]) for row in np.eye(4)])
    photon = np.repeat(density*w*(1+.012*x-.025*x*x),2,axis=0)
    inequalities = []
    for row in meter["frames"]:
        if row["split"]=="holdout":
            continue
        k = row["order"]
        signs = np.tile([1,-1],4) if row["component"]=="Q" else np.ones(8)
        u,v = net(result,row["id"],"T")
        r,s = net(result,row["id"],"C")
        bounds = [p/g for p in ((u-s)/(u+s),(v-r)/(v+r)) for g in row["visibility"]]
        col = signs*(photon@(x**k))
        inequalities.extend([col-max(bounds)*photon.sum(axis=1),min(bounds)*photon.sum(axis=1)-col])
    for axis,bounds in zip([meter["response_W"],*np.repeat(np.eye(4),2,axis=1)],
                           [result["residual_W"],*result["knot_bounds"]]):
        for sign,value in zip((1,-1),bounds):
            exact = linprog(sign*np.array(axis),A_ub=inequalities,b_ub=np.zeros(len(inequalities)),
                            A_eq=np.ones((1,8)),b_eq=[1],options={"primal_feasibility_tolerance":1e-10})
            assert exact.success and abs(sign*value-exact.fun)<1e-9


if __name__=="__main__":
    rays,coeff = quadrature(),independent(16,5)
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,powers in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        meter,p = measure(rays,powers,coeff,7722+j)
        meter["knot_fractions"] = None
        truth = .95*replay(rays,powers)[1]
        for extra in (False,True):
            if extra:
                meter["frames"].extend(intensities(rays,7731+j))
            if "--export" in sys.argv and not extra:
                continue
            for n in ((1,) if "--export" in sys.argv else (0,1,3)):
                cal = references()
                if not n:
                    cal.update(slope=[.012,.012],curvature=[-.025,-.025])
                request = dict(calibration=cal,meter=meter,panels=n or 1)
                if "--export" in sys.argv:
                    print(json.dumps(request))
                    raise SystemExit
                result = solve(**request)
                if not n:
                    check(rays,meter,result)
                if result["witness"]:
                    witness(rays,cal,meter,result)
                a,b = result["calibration"]["holdout"][0]["ratio"]
                assert a<=.8*(1+.012*.5-.025*.25)<=b
                lo,hi = result["holdout"][0]["share"]
                l,r = result["residual_W"]
                assert lo<=p<=hi and l<=truth<=r and all(u<=.25<=v for u,v in result["knot_bounds"])
                ok = result["status"]==("above" if truth>0 else "below")
                if "--export" not in sys.argv:
                    print(j,extra,n,result["status"],[l,r],result["knot_bounds"],b-a,hi-lo,
                          ok and b-a<=.01 and hi-lo<=.01 and r-l<1e-4,flush=True)
