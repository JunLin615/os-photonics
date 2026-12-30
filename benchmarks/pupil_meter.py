"""Raw photon reading of degenerate moment spectra, #7 comment 8226198317."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_meter import compare
from pupil_null import independent,quadrature,replay,offsets


def share(rays,powers,k,v,compensation):
    z,w,_,_ = rays
    plus,minus = powers.reshape(4,2).T/[8,16,16,8]
    total = np.interp(z,offsets,plus+minus)
    q = np.interp(z,offsets,plus-minus)/total
    wl = z+532
    eta = 1 if compensation is None else compensation/wl
    t,c = [eta*(1+sign*v*(z/24)**k*q)/2 for sign in (1,-1)]
    assert np.all(t>=0) and np.all(c>=0) and np.max(t+c)<=1+1e-14
    photons = wl*total*w
    return photons@t/(photons@(t+c))


def data(rays,powers,coeff,total,seed):
    rng = np.random.default_rng(seed)
    frames = []
    for i,k in enumerate((0,1,2,3,1)):
        p = share(rays,powers,k,.98,500)
        t,c,a,b = map(int,rng.poisson([total*p+300,total*(1-p)+500,3000,5000]))
        frames.append(dict(id="p"+str(i),split="holdout" if i==4 else "fit",T=t,C=c,
                           dark=dict(id="off"+str(i),T=a,C=b,duration_ratio=10),
                           visibility=[.9799,.9801],component="Q",order=k))
    return dict(source="synthetic compensated moment readout",kind="synthetic",offsets_nm=offsets,
                anchor_nm=532,scale_nm=24,compensation_nm=500,knot_fractions=[.25]*4,
                response_W=(.95*coeff[:8]).tolist(),mixture_axes=[[1,0,0],[-1,0,0]],frames=frames,
                risk=.01,stationary=True,core_only=True,stable_dark=True,balanced_gain=True,
                simultaneous=True,unsaturated=True,independent_poisson=True)


def check(rays,case,result):
    powers = np.array([float(F(v)) for v in result["joint_weights"]])
    for row in case["frames"]:
        key = row["id"]
        record = result["replay"][key]
        p = share(rays,powers,row["order"],float(F(record["visibility"])),case["compensation_nm"])
        assert abs(p-float(F(record["share"])))<1e-12
        raw = result["counts"][key]
        for port,rate in zip("TC",(p,1-p)):
            a,b = raw["on_means"][key][port]
            c,d = raw["dark_mean"][port]
            assert a-d-.00001<=rate*float(F(record["brightness"]))<=b-c+.00001


if __name__=="__main__":
    rays = quadrature()
    coeff = independent(16,5)
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,powers in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        truth = .95*replay(rays,powers)[1]
        for i,total in enumerate((1e8,1e9)):
            request = data(rays,powers,coeff,total,7681+2*j+i)
            if "--export" in sys.argv:
                print(json.dumps(request))
                raise SystemExit
            for n in (3,4):
                case = dict(request,frames=request["frames"][:n]+request["frames"][-1:])
                result = compare(**case)
                check(rays,case,result)
                fit = result["fit"]
                a,b = fit["residual_W"]
                assert a<=truth<=b
                lo,hi = result["holdout"][0]["share"]
                assert lo<=.5<=hi
                ok = fit["status"]==("above" if truth>0 else "below") and hi-lo<=.01 and b-a<1e-4
                print(j,total,n,truth,a,b,hi-lo,ok)
                control = dict(case,compensation_nm=None)
                flat = compare(**control)
                if "joint_weights" in flat:
                    check(rays,control,flat)
                print("Flat",flat["status"],flat.get("fit",{}).get("residual_W"))
                bad = deepcopy(case)
                bad["frames"][-1]["T"] += int(total*.1)
                changed = compare(**bad)
                assert changed["status"]=="holdout_mismatch" and changed["fit"]==fit
