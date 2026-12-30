"""Compatible powers after holdouts, #7 comment 8227334383."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from scipy.optimize import linprog
from pupil_band import cases, sample, tail, verify as broad
from pupil_meter_lines import generate, verify as narrow, references, solve, net
from pupil_transfer import matrix
from pupil_wings import inputs
from pupil_shutters import check
from os_photonics.pupil_counts import prepare
from os_photonics.pupil_stokes import SharedMonitor


def optical(band,pol,n):
    grid,w = np.polynomial.legendre.leggauss(n)
    z,m = sample(n) if band else ([690],[1])
    t = sum(weight*a*b/4*matrix(wl,1,(.735+.001*u)**2+(.001*v)**2,pol)
            for wl,weight in zip(z,m) for u,a in zip(grid,w) for v,b in zip(grid,w))
    return float(.95*(t-.04))


def inequalities(meter,result,rays,band):
    z,w,_,_ = rays
    x = z/24
    hats = np.array([np.interp(z,[-24,-8,8,24],p/[8,16,16,8]) for p in np.eye(4)])
    photons = np.repeat(hats*(450*w*(1+.012*x-.025*x*x)),2,axis=0)
    cuts = []
    for row in meter["frames"]:
        key = row["id"]
        a,b = net(result,key,"T")
        u,v = net(result,key,"C")
        bounds = [r/k for r in ((a-v)/(a+v),(b-u)/(b+u)) for k in row["visibility"]]
        sign = np.tile([1,-1],4) if row["component"]=="Q" else np.ones(8)
        e,c = meter["outside"]["responses"][key]["red"]
        diff,total = tail(8,c) if band else (690*e*c,690*e)
        if row["component"]=="contrast":
            pattern = np.array(row["contrast"]).reshape(4,2)
            curves = np.array([np.interp(z,[-24,-8,8,24],pattern[:,k%2]) for k in range(8)])
            num = np.r_[np.sum(photons*curves,axis=1),diff]
        else:
            num = np.r_[sign*(photons@(x**row["order"])),diff]
        den = np.r_[photons.sum(axis=1),total]
        cuts.extend([(num-max(bounds)*den)/450,(min(bounds)*den-num)/450])
    for row in meter["outside"]["guard"]["frames"]:
        a,b = net(result["guard"],row["id"],"T")
        u,v = net(result["guard"],row["id"],"C")
        core,red = row["signal"]
        ratio = np.r_[[core[0]]*8,red[0]]
        cuts.extend([a/v-ratio,ratio-b/u])
    return np.array(cuts)


def pilot():
    design = SharedMonitor(**inputs["design"])
    data = prepare(**inputs["observation"],alpha=.02)
    for key,row in zip(data["patterns"],data["counts"]["rows"]):
        level = 2000000 if key=="clear" else 1000000
        keep = 1 if key=="clear" else .95
        for port,mean,dark in (("signal",level*keep*1.2,3),("reference",level,1)):
            a,b = row[port]["on"]
            u,v = row[port]["dark_on_scale"]
            assert a<=mean+dark<=b and u<=dark<=v
    assert design.recipe()["tiles"]==(2,2)
    for readings in data["reading_family"]:
        _,args = design._constraints(readings=readings,**inputs["assessment"])
        if args and all(lo<=F(19,20)*sum(caps)<=hi for caps,lo,hi in args[0]):
            return
    raise AssertionError("uniform stop incompatible")


if __name__=="__main__":
    pilot()
    export_pair = "--witness" in sys.argv
    cal = dict(references(),slope=[.012]*2,curvature=[-.025]*2,amplitude=[.8]*2)
    for j,rays,finite,_,_ in cases():
        core = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14]).reshape(4,2)
        core = (core[:,::-1] if j else core).flatten()
        line = generate(rays,np.r_[np.array(finite["response_W"])/.95,0,0],
                        core,(.0005,.002)[j],7741+j)[0]
        for band,meter in enumerate((line,finite)):
            endpoints,shutters = [],[]
            for pol in ("s","p"):
                if export_pair and (j,band,pol)!=(1,0,"p"):
                    continue
                red = optical(band,pol,12)
                assert abs(red-optical(band,pol,8))<1e-10
                meter["outside"]["lines"]["red"]["response_W"] = red
                request = dict(meter=meter,calibration=cal,joint_extrema=True)
                if "--export" in sys.argv:
                    print(json.dumps(request))
                    raise SystemExit
                result = solve(**request)
                for row in cal["frames"]:
                    a,b = net(result["calibration"],row["id"],"T")
                    u,v = net(result["calibration"],row["id"],"C")
                    assert a/v<=.8*(1+.012*row["x"]-.025*row["x"]**2)<=b/u
                cuts = inequalities(meter,result,rays,band)
                weights = np.array(meter["response_W"]+[red])
                for sign,edge in zip((1,-1),result["joint_at_witness"]):
                    point = np.array([float(F(x)) for x in edge["powers"]])
                    trial = dict(result,witness=dict(result["witness"],**edge))
                    (broad if band else narrow)(rays,meter,trial)
                    value = float(F(edge["residual_W"]))
                    assert max(cuts@point)<1e-12 and abs(weights@point-value)<1e-12
                    lp = linprog(sign*weights,A_ub=cuts,b_ub=np.zeros(len(cuts)),
                                 A_eq=np.ones((1,9)),b_eq=[1],options={"primal_feasibility_tolerance":1e-10})
                    assert lp.success and abs(sign*value-lp.fun)<1e-10
                    endpoints.append(value)
                    pair = check(point,band,pol)
                    shutters.extend(pair)
                    if export_pair:
                        if sign==1:
                            continue
                        assert min(pair)<0<max(pair)
                        print(json.dumps(dict(kind="synthetic",request=request,
                                   design=inputs["design"],observation=inputs["observation"],
                                   assessment=inputs["assessment"],pilot_risk=.02,
                                   pilot_ratio=1.2,shift=[0,0],outside_local=pol,
                                   edge="maximum",witness=edge,blocked_fraction=.05,
                                   blocked_edges=["low_u","high_u"],residual_W=pair)))
                        raise SystemExit
                    print("shutters",j,band,pol,sign,list(map(float,pair)),min(pair)<0<max(pair),flush=True)
                print(j,band,pol,result["residual_W"],endpoints[-2:],flush=True)
            if export_pair:
                continue
            lo,hi = min(endpoints),max(endpoints)
            print("opposite",lo<0<hi,"wide",hi-lo>1e-4,flush=True)
            print("binary range",min(shutters),max(shutters),np.ptp(shutters)>1e-4,flush=True)
