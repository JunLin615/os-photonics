"""Finite red band calibration, #7 comment 8226874331."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_meter_lines import _response, _spectrum
from pupil_meter_lines import (
    generate, pair, solve, quadrature, independent, replay, line, references, net,
)


nodes = [650,680,700,730]
density = [0,1,2,0]
efficiency = [.2,.3,.5,.8]
shape = dict(wavelength_nm=nodes,density_nm=density)


def sample(n):
    x,w = np.polynomial.legendre.leggauss(n)
    z = np.concatenate([(a+b+(b-a)*x)/2 for a,b in zip(nodes,nodes[1:])])
    mass = np.concatenate([(b-a)*w/2 for a,b in zip(nodes,nodes[1:])])*np.interp(z,nodes,density)
    return z,mass/mass.sum()


def tail(n,contrast):
    z,m = sample(n)
    photons = m*z*np.interp(z,nodes,efficiency)
    return np.array([photons@np.interp(z,nodes,contrast),photons.sum()])


def film(n):
    z,m = sample(n)
    return m@[line(wl,n) for wl in z]


def predict(rays,powers,row,contrast,d,c,v):
    z,w,_,_ = rays
    x = z/24
    t,r = powers[:8].reshape(4,2).T/[8,16,16,8]
    base = 450*w*(1+d*x+c*x*x)
    total = base@np.interp(z,[-24,-8,8,24],t+r)
    state = t-r if row["component"]=="Q" else t+r
    diff = (base*x**row["order"])@np.interp(z,[-24,-8,8,24],state)
    extra,light = powers[-1]*tail(8,contrast)
    return (1+v*(diff+extra)/(total+light))/2


def cases():
    rays,coeff = quadrature(),independent(16,5)
    red = film(12)
    assert abs(red-film(8))<1e-10
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,core in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        f,seed = (.0005,.002)[j],9051+j
        meter,_,guard = generate(rays,coeff,core,f,seed)
        control = deepcopy(meter["outside"])
        outside = meter["outside"]
        outside["lines"]["red"] = dict(shape,response_W=float(red))
        rng = np.random.default_rng(seed)
        powers = np.r_[core*(1-f),f]
        for row in meter["frames"]:
            key = row["id"]
            level = control["responses"][key]["red"][1]
            contrast = [round(level+x,2) for x in (-.1,0,.08,.15)]
            reading = [efficiency,contrast]
            outside["responses"][key]["red"] = reading
            exact = np.array(list(map(float,_response(*_spectrum(shape),reading,F(1)))))
            for n in (4,8):
                assert max(abs(exact-tail(n,contrast)))<1e-12
            p = predict(rays,powers,row,contrast,.012,-.025,.98)
            if row["split"]=="holdout":
                held = p
            row.update(pair(rng,key,p,1-p))
        # Draw guard counts after the updated science frames.
        for row in outside["guard"]["frames"]:
            a,b = np.array(row["signal"])[:,0]
            row.update(pair(rng,row["id"],a*(1-f)+b*f,1))
        control["guard"] = outside["guard"]
        truth = (1-f)*.95*replay(rays,core)[1]+f*red
        yield j,rays,meter,control,(truth,held,guard,f)


def verify(rays,meter,result):
    witness = result["witness"]
    powers = np.array([float(F(x)) for x in witness["powers"]])
    d,c = (float(F(witness[x])) for x in ("slope","curvature"))
    for row in meter["frames"]:
        key = row["id"]
        reading = witness["replay"][key]
        contrast = meter["outside"]["responses"][key]["red"][1]
        share = predict(rays,powers,row,contrast,d,c,float(F(reading["visibility"])))
        assert abs(share-float(F(reading["share"])))<1e-12
        for port,ratio in zip("TC",(share,1-share)):
            lo,hi = net(result,key,port)
            assert lo-1e-5<=ratio*float(F(reading["brightness"]))<=hi+1e-5
    for row in meter["outside"]["guard"]["frames"]:
        key = row["id"]
        a,b = net(result["guard"],key,"T")
        u,v = net(result["guard"],key,"C")
        ratio = np.array(row["signal"])[:,0]@[1-powers[-1],powers[-1]]
        assert a/v-1e-12<=ratio<=b/u+1e-12


if __name__=="__main__":
    for j,rays,meter,control,(truth,held,guard,f) in cases():
        if "--export" in sys.argv:
            print(json.dumps(dict(meter=meter,calibration=references())))
            break
        for known in (True,False):
            cal = references()
            if known:
                cal.update(slope=[.012,.012],curvature=[-.025,-.025])
            result = solve(meter=meter,calibration=cal)
            if result["witness"]:
                verify(rays,meter,result)
            l,r = result["residual_W"]
            ok = result["status"]==("above" if truth>0 else "below") and r-l<1e-4
            for interval,true,budget in ((result["outside_bounds"][0],f,1),
                    (result["holdout"][0]["share"],held,.01),
                    (result["guard_holdout"][0]["ratio"],guard,.003),
                    (result["calibration"]["holdout"][0]["ratio"],.8*(1+.012*.5-.025*.25),.01),
                    ((l,r),truth,1e-4)):
                a,b = interval
                assert a<=true<=b
                ok &= b-a<=budget
            print(j,known,truth,result["status"],[l,r],ok,flush=True)
            wrong = solve(meter=dict(meter,outside=control),calibration=cal)
            print("690 nm",wrong["status"],wrong.get("residual_W"),flush=True)
