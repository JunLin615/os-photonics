"""Optimized equal-count spline witnesses, #7 comment 8228774397."""
from fractions import Fraction as F
import json
import sys
import numpy as np

from os_photonics.pupil_gauge_spline import solve
from pupil_gauge import request, densities, scatter
from pupil_analyzer import layers


def transfer(wl,h,pol):
    def medium(n):
        q = np.sqrt(n*n-h)
        return q,q if pol=="s" else n*n/q
    a,b,c,d = 1,0,0,1
    for layer in layers:
        q,y = medium(layer["n"])
        phase = 2*np.pi*q*layer["thickness_nm"]/wl
        s,t = np.cos(phase),1j*np.sin(phase)
        a,b,c,d = a*s+b*t*y,a*t/y+b*s,c*s+d*t*y,c*t/y+d*s
    air,glass = medium(1)[1],medium(1.52)[1]
    return 4*air*glass/abs(air*a+air*glass*b+c+glass*d)**2


def sample(n,point,method,z):
    g,w = np.polynomial.legendre.leggauss(n)
    u = np.concatenate([start+.00005+.000475*(g+1) for start in (.734,.735)])
    h = u[:,None]**2+(.001*g)**2
    fraction = u[:,None]**2/h
    area = np.tile(w,2)[:,None]*w/8
    source = densities(z,point)
    throughput = []
    for block in np.array_split(z+532,max(1,len(z)//96)):
        s,p = [method(block[:,None,None],h,pol) for pol in ("s","p")]
        throughput.extend(np.stack([np.sum((s+(p-s)*fraction)*area,axis=(1,2)),
                                    np.sum((p+(s-p)*fraction)*area,axis=(1,2))],axis=1))
    return source,.95*(np.array(throughput)-.04)


def columns(n,size,point,method,grid=None):
    g,w = np.polynomial.legendre.leggauss(n)
    if grid is None:
        grid = np.linspace(-1,1,size+1)
    delta = np.diff(grid)[:,None]*12
    z = (24*grid[:-1,None]+delta*(1+g)).ravel()
    source,response = sample(n,point,method,z)
    target = np.sum(source*response,axis=1)
    def integrate(values):
        weights = values.reshape(size,n)*w*delta
        return np.r_[weights@((1-g)/2),0]+np.r_[0,weights@((1+g)/2)]
    moments = [integrate(row*(z/24)**k) for row in source.T for k in range(4)]
    return integrate(target),np.array(moments)


def main():
    data,_,exact,_,_,_ = request(exact=True)
    powers = [list(map(str,exact[i:8:2])) for i in (0,1)]
    point = np.array(list(map(float,exact)))
    baseline = point@data["optics"]["response_W"]["low"]
    for size in (24,48,96):
        first,moments = columns(8,size,point,transfer)
        second,_ = columns(12,size,point,scatter)
        assert np.sum(abs(first-second))<1e-9
        for order in range(4):
            args = dict(offsets_nm=[-24,-8,8,24],scale_nm=24,anchor_nm=532,compensation_nm=450,
                        slope=.012,curvature=-.025,powers_by_state=powers,standards_x=[-1,1,.5,0,-.5,-.75],
                        order=order,maximum=.05,response_W=second.tolist())
            if "--export" in sys.argv:
                if order==3 and size==48:
                    print(json.dumps(args))
                    return
                continue
            result = solve(**args)
            vector = np.array([float(F(x)) for x in result["modulation"]])
            assert max(abs(vector))<=.05 and all(vector[int((x+1)*size/2)]==0 for x in args["standards_x"])
            assert np.max(abs((moments@vector).reshape(2,4)[:,:order+1]))<1e-13
            l,h = result["change_W"]
            assert abs(l-first@vector)<1e-9 and abs(l-second@vector)<1e-13
            print(size,order,l,h-l,baseline-l/5,baseline-l,flush=True)


if __name__=="__main__":
    main()
