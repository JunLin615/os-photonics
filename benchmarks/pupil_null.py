"""Fixed knot powers and identical Q moments, #7 comment 8226100593."""
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from os_photonics.pupil_moments import enclose
from pupil_attribution import independent
from pupil_transfer import offsets,matrix,line


def quadrature():
    # Directly interpolate the two spectral densities at physical
    # wavelengths. The two end hats have half the interior area.
    w,r = np.polynomial.legendre.leggauss(16)
    a,b = np.polynomial.legendre.leggauss(5)
    rays = []
    for start in offsets[:-1]:
        for z,weight in zip(start+8*(1+w),8*r):
            diff = mean = 0.
            for i,du in zip(a,b):
                for j,dv in zip(a,b):
                    u,v = .735+.001*i,.001*j
                    h = u*u+v*v
                    p,s = [matrix(532+z,1,h,pol) for pol in ("p","s")]
                    mean += du*dv*(p+s)/8
                    diff += du*dv*(p-s)*(u*u-v*v)/(8*h)
            rays.append((z,weight,mean,diff))
    return np.array(rays).T


def replay(rays,fractions):
    z,w,t,d = rays
    plus,minus = fractions.reshape((4,2)).T/[8,16,16,8]
    q = np.interp(z,offsets,plus-minus)
    density = np.interp(z,offsets,plus+minus)
    assert abs(w@density-1)<1e-12
    return np.array([w@(q*(z/24)**k) for k in range(4)]),w@(density*(t-.04)+q*d)


if __name__=="__main__":
    coeff = independent(16,5)
    assert np.max(abs(coeff-independent(8,3)))<=1e-10
    rays = quadrature()
    basis = np.array([replay(rays,v)[0] for v in np.eye(8)]).T
    for count,error in ((1,0),(2,0),(3,0),(4,0),(4,.002)):
        limits = [dict(order=k,component="Q",interval=[-error,error]) for k in range(count)]
        cuts = np.vstack((basis[:count],-basis[:count]))
        for red in (0,.0025,.005,.010):
            response = .95*(1-red)*coeff[:8]
            fixed = float(red*line(690,8))
            result = enclose(source="synthetic core with independent matrices",offsets_nm=offsets,
                             scale_nm=24,limits=limits,knot_fractions=[.25]*4,mixture_axes=[[1,0,0],[-1,0,0]],
                             response_W=response.tolist(),fixed_W=fixed)
            for side,sign,value in zip(("minimum","maximum"),(1,-1),result["residual_W"]):
                record = result[side]
                v = np.array([float(Fraction(x)) for x in record["fractions"]])
                moments,watts = replay(rays,v)
                assert abs(value-(.95*(1-red)*watts+fixed))<1e-10
                assert np.max(abs(moments[:count]))<=error+1e-12
                optimum = linprog(sign*response,A_ub=cuts,b_ub=np.full(2*count,error),
                                  A_eq=np.repeat(np.eye(4),2,axis=1),b_eq=[.25]*4)
                assert optimum.success and abs(value-sign*optimum.fun-fixed)<1e-10
            print(count,error,red,result["status"],result["residual_W"],result["width_W"]<1e-4)
