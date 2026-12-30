"""Meter with outside light, #7 comment 8226493822."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_standard import solve
from pupil_free import intensities,measure,replay,quadrature,references,independent,net
from pupil_transfer import line


def rates(rays,powers,d,c):
    z,w,_,_ = rays
    x = z/24
    t,r = np.asarray(powers[:8]).reshape(4,2).T/[8,16,16,8]
    density = np.interp(z,[-24,-8,8,24],t+r)
    polarization = np.interp(z,[-24,-8,8,24],t-r)
    q = np.divide(polarization,density,out=np.zeros_like(density),where=density>0)
    mass = 450*(1+d*x+c*x*x)*w*density
    outside = 690*.4*powers[-1]
    def evaluate(order,component,v,contrast):
        s = q if component=="Q" else 1
        t = mass@((1+v*x**order*s)/2)+outside*(1+v*contrast)/2
        return t/(mass.sum()+outside)
    return evaluate


def pair(rng,key,t,c):
    a,b,x,y = map(int,rng.poisson([t*1e9+300,c*1e9+500,3000,5000]))
    return dict(id=key,T=a,C=b,dark=dict(id="off"+key,T=x,C=y,duration_ratio=10))


def generate(rays,coeff,core,fraction,seed):
    rng = np.random.default_rng(seed)
    meter,_ = measure(rays,core,coeff,seed)
    meter["frames"].extend(intensities(rays,seed))
    meter.update(core_only=False,knot_fractions=None)
    powers = np.r_[core*(1-fraction),fraction]
    responses = {}
    evaluate = rates(rays,powers,.012,-.025)
    for row,contrast in zip(meter["frames"],[0,0,0,0,0,.4,.6,.8]):
        p = evaluate(row["order"],row["component"],.98,contrast)
        if row["split"]=="holdout":
            held = p
        row.update(pair(rng,row["id"],p,1-p))
        responses[row["id"]] = dict(red=[.4,contrast])
    rows = []
    for i,(a,b) in enumerate(((.0005,.8),(.001,.5))):
        ratio = a*(1-fraction)+b*fraction
        rows.append(dict(pair(rng,"g"+str(i),ratio,1),signal=[[a,a],[b,b]],reference=[[1,1],[1,1]],
                         split="fit" if i==0 else "holdout"))
    guard = dict(kind="synthetic",source="independent guard",bands=["core","red"],frames=rows,
                 simultaneous=True,independent_poisson=True,unsaturated=True,fixed_distribution=True)
    meter["outside"] = dict(guard=guard,guard_risk=.01,responses=responses,same_distribution=True,
                            lines=dict(red=dict(wavelength_nm=690,response_W=float(line(690,8)))))
    return meter,held,ratio


def verify(rays,meter,result):
    point = result["witness"]
    powers = np.array([float(F(x)) for x in point["powers"]])
    assert abs(sum(powers)-1)<1e-12
    evaluate = rates(rays,powers,float(F(point["slope"])),float(F(point["curvature"])))
    for row in meter["frames"]:
        key = row["id"]
        sample = point["replay"][key]
        v = float(F(sample["visibility"]))
        p = evaluate(row["order"],row["component"],v,meter["outside"]["responses"][key]["red"][1])
        assert abs(p-float(F(sample["share"])))<1e-12
        for port,rate in zip("TC",(p,1-p)):
            low,high = net(result,key,port)
            assert low-.00001<=rate*float(F(sample["brightness"]))<=high+.00001
    for row in meter["outside"]["guard"]["frames"]:
        key = row["id"]
        a,b = net(result["guard"],key,"T")
        u,v = net(result["guard"],key,"C")
        ratio = np.array(row["signal"])[:,0]@[1-powers[-1],powers[-1]]
        assert a/v-1e-12<=ratio<=b/u+1e-12


if __name__=="__main__":
    rays,coeff = quadrature(),independent(16,5)
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    assert abs(line(690,8)-line(690,4))<1e-10
    for j,core in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        f = (.0005,.002)[j]
        meter,held,guard = generate(rays,coeff,core,f,7741+j)
        truth = (1-f)*.95*replay(rays,core)[1]+f*line(690,8)
        if "--export" in sys.argv:
            print(json.dumps(dict(meter=meter,calibration=references())))
            raise SystemExit
        ignored = deepcopy(meter)
        del ignored["outside"]
        ignored["core_only"] = True
        for exact in (True,False):
            cal = references()
            if exact:
                cal.update(slope=[.012,.012],curvature=[-.025,-.025])
            result = solve(calibration=cal,meter=meter)
            if result["witness"]:
                verify(rays,meter,result)
            a,b = result["outside_bounds"][0]
            x,y = result["guard_holdout"][0]["ratio"]
            l,r = result["residual_W"]
            p,q = result["holdout"][0]["share"]
            assert a<=f<=b and x<=guard<=y and l<=truth<=r and p<=held<=q
            ok = result["status"]==("above" if truth>0 else "below")
            print(j,exact,truth,result["status"],[l,r],[a,b],y-x,q-p,
                  ok and r-l<1e-4 and y-x<=.003 and q-p<=.01,flush=True)
            control = solve(calibration=cal,meter=ignored)
            print("Ignore",control["status"],control.get("residual_W"),flush=True)
