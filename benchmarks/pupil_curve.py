"""Interior standards for a curved response, #7 comment 8226344621."""
from copy import deepcopy
from fractions import Fraction
import numpy as np
from scipy.spatial import ConvexHull
from os_photonics.pupil_standard import solve
from pupil_standard import data,quadrature,replay,independent,standard,net,witness


def references():
    rng = np.random.default_rng(7721)
    rows = []
    for i,x in enumerate((-1,1,.5,0)):
        t,c,a,b = map(int,rng.poisson([8e7*(1+.012*x-.025*x*x)+300,1e8+500,3000,5000]))
        rows.append(dict(id="s"+str(i),split="holdout" if i==2 else "fit",T=t,C=c,x=x,
                         dark=dict(id="ds"+str(i),T=a,C=b,duration_ratio=10)))
    return dict(standard(),frames=rows,curvature=[-.04,.04])


def measure(rays,powers,coeff,seed):
    meter = data(rays,powers,coeff,1e9,seed)
    meter["compensation_nm"] = 450
    rng = np.random.default_rng(seed)
    z,w,_,_ = rays
    plus,minus = powers.reshape(4,2).T/[8,16,16,8]
    x = z/24
    mass = np.interp(z,meter["offsets_nm"],plus+minus)
    q = np.interp(z,meter["offsets_nm"],plus-minus)/mass
    photons = w*(1+.012*x-.025*x*x)*mass
    for row in meter["frames"]:
        p = photons@((1+.98*q*x**row["order"])/2)/photons.sum()
        t,c,a,b = map(int,rng.poisson([1e9*p+300,1e9*(1-p)+500,3000,5000]))
        row.update(T=t,C=c)
        row["dark"].update(T=a,C=b)
    return meter,p


def grid(calibration,audit):
    d,c = np.meshgrid(np.linspace(-.06,.06,121),np.linspace(-.04,.04,81))
    for prefix in ("fit","joint"):
        lo,hi = np.full_like(d,.7),np.full_like(d,.9)
        points = np.array([[float(Fraction(x)) for x in v] for v in audit[prefix+"_vertices"]])
        for row in calibration["frames"]:
            if row["split"]=="holdout" and prefix=="fit":
                continue
            a,b = net(audit,row["id"],"T")
            u,v = net(audit,row["id"],"C")
            x = row["x"]
            scale = 1+x*d+x*x*c
            lo,hi = np.maximum(lo,a/v/scale),np.minimum(hi,b/u/scale)
            response = points[:,0]*(1+x*points[:,1]+x*x*points[:,2])
            assert np.all((a/v-1e-12<=response)&(response<=b/u+1e-12))
        hull = ConvexHull(points[:,1:])
        good = np.ones_like(d,dtype=bool)
        for i,j,k in hull.equations:
            good &= i*d+j*c+k<=1e-12
        assert np.array_equal(lo<=hi,good) and good[15,72]


if __name__=="__main__":
    rays,coeff = quadrature(),independent(16,5)
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,powers in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        meter,p = measure(rays,powers,coeff,7722+j)
        truth = .95*replay(rays,powers)[1]
        for size in (3,4):
            cal = references()
            cal["frames"] = cal["frames"][:size]
            linear = solve(calibration=dict(cal,curvature=[0,0]),meter=meter)
            print("Linear",size,linear["calibration"]["status"])
            for n in (1,3):
                result = solve(calibration=cal,meter=meter,panels=n)
                audit = result["calibration"]
                grid(cal,audit)
                if result["witness"]:
                    witness(rays,cal,meter,result)
                a,b = audit["holdout"][0]["ratio"]
                assert a<=.8*(1+.012*.5-.025*.25)<=b
                lo,hi = result["holdout"][0]["share"]
                assert lo<=p<=hi
                l,r = result["residual_W"]
                assert l<=truth<=r
                ok = result["status"]==("above" if truth>0 else "below")
                print(j,size,n,audit["fit_curvature"],result["status"],[l,r],b-a,hi-lo,
                      ok and b-a<=.01 and hi-lo<=.01 and r-l<1e-4,flush=True)
                altered = deepcopy(cal)
                altered["frames"][2]["T"] += 10000000
                bad = solve(calibration=altered,meter=meter,panels=n)
                assert bad["status"]=="holdout_mismatch" and bad["residual_W"]==[l,r]
