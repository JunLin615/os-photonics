"""Same-mean challenge across six standards, #7 comment 8228647480."""
from fractions import Fraction as F
from functools import lru_cache
import json
import sys
import numpy as np
from os_photonics.pupil_gauge import solve
from pupil_shutter import request
from pupil_shutters import matrix, scatter
from pupil_attenuation import design, integrate


@lru_cache(None)
def optics(n):
    grid,w = np.polynomial.legendre.leggauss(n)
    u = np.concatenate([start+.00005+.000475*(grid+1) for start in (.734,.735)])
    h = u[:,None]**2+(.001*grid)**2
    fraction = u[:,None]**2/h
    area = np.tile(w,2)[:,None]*w/8
    rows = []
    for method in ("matrix","scatter"):
        def transmission(wl,pol):
            if method=="scatter":
                return scatter(wl,h,pol)
            return np.array([[matrix(wl,1,r,pol) for r in row] for row in h])
        z = np.concatenate([start+8*(grid+1) for start in (-24,-8,8)])
        powers = []
        for wl in 532+z:
            s,p = [transmission(wl,pol) for pol in ("s","p")]
            powers.append([np.sum(area*(s+(p-s)*fraction)),np.sum(area*(p+(s-p)*fraction))])
        tail = np.sum(area*transmission(690,"p"))
        rows.append((z,np.tile(8*w,3),np.array(powers),tail))
    return rows


def densities(z,point):
    wavelengths = [-24,-8,8,24]
    return np.stack([np.interp(z,wavelengths,row/[8,16,16,8])
                     for row in point[:8].reshape(4,2).T],axis=1)


def power(point,coeff,n):
    result = []
    for z,w,kernel,red in optics(n):
        multiplier = 1+np.polynomial.polynomial.polyval(z/24,coeff)
        mass = densities(z,point)*(w*multiplier)[:,None]
        assert abs(mass.sum()+point[-1]-1)<1e-13
        result.append(.95*((mass*kernel).sum()+red*point[-1]-.04))
    return result


def same_counts(data,rays,point,coeff):
    z,w,_,_ = rays
    x = z/24
    photon = 1+.012*x-.025*x*x
    m = 1+np.polynomial.polynomial.polyval(x,coeff)
    efficiency = 450*photon/(532+z)
    assert np.max(efficiency/m)<1 and min(m)>0
    base = densities(z,point)
    # Equal density times efficiency for both polarizations at every
    # wavelength implies equal rates under all fixed spectral kernels.
    assert np.max(abs(base*efficiency[:,None]-(base*m[:,None])*(efficiency/m)[:,None]))<1e-15
    for floor in (1,0):
        model = design(offsets_nm=[-24,-8,8,24],scale_nm=24,mixture_axes=[[1,0,0],[-1,0,0]],
                       slope=.012,curvature=-.025,response_W=data["optics"]["response_W"]["low"],
                       outside_totals=["46/75"],floor=floor)
        rates = point@integrate(rays,model)
        channels = np.array([[float(F(row[k])) for k in ("T","C")] for row in model["channels"]])
        totals = channels[-1]*(46/75*point[-1])
        for k in (0,1):
            for j in (0,1):
                weights = np.interp(z,[-24,-8,8,24],channels[k:8:2,j])
                totals[j] += (w*base[:,k]*m)@((photon/m)*weights)
        assert np.max(abs(totals-rates))<1e-14


def main():
    data,rays,exact,_,_,_ = request(exact=True)
    point = np.array(list(map(float,exact)))
    powers = [str(exact[i]+exact[i+1]) for i in range(0,8,2)]
    baseline = point@data["optics"]["response_W"]["low"]
    for order in (1,2):
        for cap in (.01,.05):
            args = dict(offsets_nm=[-24,-8,8,24],scale_nm=24,anchor_nm=532,compensation_nm=450,
                        slope=.012,curvature=-.025,core_powers=powers,
                        standards_x=[-1,1,.5,0,-.5,-.75],order=order,maximum=cap)
            if "--export" in sys.argv:
                print(json.dumps(args))
                return
            result = solve(**args)
            coeff = list(map(F,result["coefficients"]))
            assert all(sum(a*F(x)**i for i,a in enumerate(coeff))==0 for x in args["standards_x"])
            values = []
            for sign in (1,-1):
                vector = sign*np.array(list(map(float,coeff)))
                same_counts(data,rays,point,vector)
                pair = np.array([power(point,vector,n) for n in (10,14)])
                assert np.ptp(pair)<1e-9
                values.append(pair[-1,-1])
            assert abs(np.mean(values)-baseline)<1e-9
            delta = abs(values[0]-values[1])/2
            print(order,cap,values,cap*abs(baseline)/delta,flush=True)


if __name__=="__main__":
    main()
