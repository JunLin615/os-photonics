"""Background attenuation at fixed incident flux, #7 comment 8227829601."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_attenuation import design
from pupil_swap_power import request, solve, verify


def integrate(rays,model):
    z,w,_,_ = rays
    x = z/24
    knots = [-24,-8,8,24]
    channels = model["channels"]
    rates = np.array([[float(F(row[k])) for k in ("T","C")] for row in channels])
    assert np.min(rates)>=0 and np.max(rates.sum(axis=1))<=1+1e-15
    powers = []
    for k in range(8):
        density = np.interp(z,knots,np.eye(4)[k//2])/[8,16,16,8][k//2]
        photons = w*density*(1+.012*x-.025*x*x)
        powers.append([photons@np.interp(z,knots,rates[k%2:8:2,j]) for j in (0,1)])
    return np.array(powers+[rates[-1]*46/75])


def capture(seed,budget,drift,total,reference,difference,model):
    rng = np.random.default_rng(seed)
    frames,shares = [],[]
    for split in ("fit","holdout"):
        for sign in (1,-1):
            key = split+str(sign)
            d = drift if sign<0 else 1
            # One common incident scale per direction, including when
            # the analyzer discards photons. The gain pair averages to one.
            flux = budget/(2*reference)
            t = flux*(total+sign*.98*difference)*1.03*d/2.03
            c = flux*(total-sign*.98*difference)/2.03
            a,b,u,v = map(int,rng.poisson([t+300,c+500,3000,5000]))
            frames.append(dict(id=key,sign=sign,split=split,T=a,C=b,drift=[1,d],
                               dark=dict(id="off"+key,T=u,C=v,duration_ratio=10)))
            if split=="holdout":
                shares.append(t/(t+c))
    return dict(source="synthetic passive exchange",kind="synthetic",frames=frames,
                risk=.01,gain_ratio=[.9,1.1],visibility=[.9799,.9801],photon_total=model["photon_total"],
                scale_per_W=model["scale_per_W"],error_W=1e-9,stationary=True,symmetric_swap=True,
                independent_poisson=True,stable_dark=True,simultaneous=True,unsaturated=True),shares


if __name__=="__main__":
    data,rays,point,_,_,_ = request()
    weights = data["optics"]["response_W"]["low"]
    truth = weights@point
    inputs = dict(offsets_nm=[-24,-8,8,24],scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]],
                  slope=.012,curvature=-.025,response_W=weights,outside_totals=["46/75"])
    if "--design" in sys.argv:
        print(json.dumps(inputs))
        raise SystemExit
    reference = sum(point@integrate(rays,design(**inputs,floor=1)))
    for i,budget in enumerate((10**8,10**10,10**12)):
        for j,floor in enumerate((1,0)):
            model = design(**inputs,floor=floor)
            rates = integrate(rays,model)
            assert max(abs(rates.sum(axis=1)-np.array([float(F(x)) for x in model["component_totals"]])))<1e-12
            assert max(abs((rates[:,0]-rates[:,1])/float(F(model["scale_per_W"]))-weights))<1e-12
            a,b = point@rates
            total = a+b
            assert model["photon_total"][0]<=total<=model["photon_total"][1]
            for k,drift in enumerate((1,1.00004)):
                case,shares = capture(10900+100*i+10*j+k,budget,drift,total,reference,a-b,model)
                result = solve(**case)
                verify(case,result)
                lo,hi = result["residual_W"]
                assert lo<=truth<=hi
                ok = lo>0 and hi-lo<1e-4
                for row,target in zip(result["holdout"],shares):
                    x,y = row["share"]
                    assert x<=target<=y
                    ok &= y-x<=.01
                exact = solve(**dict(case,photon_total=[float(total)]*2))
                l,r = exact["residual_W"]
                assert l<=truth<=r
                print(budget,floor,drift,total/reference,[lo,hi],ok,[l,r],l>0 and r-l<1e-4,flush=True)
