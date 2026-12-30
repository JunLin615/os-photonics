"""Independent power-monitor standards, #7 comment 8226268304."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_standard import solve
from pupil_meter import data,quadrature,replay,independent


def standard():
    rng = np.random.default_rng(7691)
    rows = []
    for i,x in enumerate((-1,1,.5)):
        t,c,a,b = map(int,rng.poisson([8e7+300,1e8+500,3000,5000]))
        rows.append(dict(id="s"+str(i),split="fit" if i<2 else "holdout",T=t,C=c,x=x,
                         dark=dict(id="ds"+str(i),T=a,C=b,duration_ratio=10)))
    return dict(source="synthetic power monitor",kind="synthetic",slope=[-.06,.06],amplitude=[.7,.9],
                stable_response=True,independent=True,power_monitor=True,independent_poisson=True,
                stable_dark=True,simultaneous=True,unsaturated=True,frames=rows,risk=.01)


def net(report,key,port):
    counts = report["counts"][key]
    a,b = counts["on_means"][key][port]
    c,d = counts["dark_mean"][port]
    return max(0,a-d),b-c


def grid_test(calibration,report):
    grid = np.linspace(-.06,.06,12001)
    low,high = np.full_like(grid,.7),np.full_like(grid,.9)
    for i,row in enumerate(calibration["frames"]):
        key,x = row["id"],row["x"]
        a,b = net(report,key,"T")
        c,d = net(report,key,"C")
        low = np.maximum(low,a/d/(1+x*grid))
        high = np.minimum(high,b/c/(1+x*grid))
        if i:
            u,v = report["fit_slope" if i==1 else "joint_slope"]
            assert np.array_equal((u<=grid)&(grid<=v),low<=high)
            assert u<=0<=v<24/532


def witness(rays,calibration,meter,result):
    record = result["witness"]
    c = float(F(record.get("curvature","0")))
    d,a = map(lambda x:float(F(x)),(record["slope"],record["amplitude"]))
    for row in calibration["frames"]:
        p,q = net(result["calibration"],row["id"],"T")
        r,s = net(result["calibration"],row["id"],"C")
        assert p/s-1e-12<=a*(1+d*row["x"]+c*row["x"]**2)<=q/r+1e-12
    z,w,_,_ = rays
    plus,minus = np.array([float(F(x)) for x in record["powers"]]).reshape(4,2).T/[8,16,16,8]
    density = np.interp(z,meter["offsets_nm"],plus+minus)
    q = np.divide(np.interp(z,meter["offsets_nm"],plus-minus),density,out=np.zeros_like(density),where=density>0)
    eta = 450*(1+d*z/24+c*(z/24)**2)/(532+z)
    photons = (532+z)*w*eta*density
    for row in meter["frames"]:
        key = row["id"]
        reading = record["replay"][key]
        v = float(F(reading["visibility"]))
        state = q if row["component"]=="Q" else 1
        share = photons@((1+v*state*(z/24)**row["order"])/2)/photons.sum()
        assert abs(share-float(F(reading["share"])))<1e-12
        for port,r in zip("TC",(share,1-share)):
            lo,hi = net(result,key,port)
            assert lo-.00001<=r*float(F(reading["brightness"]))<=hi+.00001


if __name__=="__main__":
    rays = quadrature()
    coeff = independent(16,5)
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    calibration = standard()
    for j,powers in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        truth = .95*replay(rays,powers)[1]
        for i,total in enumerate((1e8,1e9)):
            meter = data(rays,powers,coeff,total,7681+2*j+i)
            meter["compensation_nm"] = 450
            for n in (1,8):
                request = dict(calibration=calibration,meter=meter,panels=n)
                if "--export" in sys.argv:
                    print(json.dumps(request))
                    raise SystemExit
                result = solve(**request)
                audit = result["calibration"]
                grid_test(calibration,audit)
                a,b = audit["holdout"][0]["ratio"]
                assert a<=.8<=b
                low,high = result["holdout"][0]["share"]
                assert low<=.5<=high
                l,r = result["residual_W"]
                assert l<=truth<=r
                if result["witness"]:
                    witness(rays,calibration,meter,result)
                ok = result["status"]==("above" if truth>0 else "below")
                print(j,total,n,audit["fit_slope"],[a,b],result["status"],[l,r],high-low,
                      ok and b-a<=.01 and high-low<=.01 and r-l<1e-4,flush=True)
                bad = deepcopy(request)
                bad["calibration"]["frames"][2]["T"] += 10000000
                altered = solve(**bad)
                assert altered["status"]=="holdout_mismatch" and altered["residual_W"]==[l,r]
