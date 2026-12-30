"""Exact independent moment checks, #7 comment 8228728023."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from os_photonics.pupil_gauge_moments import solve
from pupil_gauge import request, densities, same_counts, power


def main():
    data,rays,exact,_,_,_ = request(exact=True)
    point = np.array(list(map(float,exact)))
    powers = [list(map(str,exact[i:8:2])) for i in (0,1)]
    baseline = point@data["optics"]["response_W"]["low"]
    z,w,_,_ = rays
    x = z/24
    density = densities(z,point)
    for order in range(4):
        for cap in (.01,.05):
            args = dict(offsets_nm=[-24,-8,8,24],scale_nm=24,anchor_nm=532,compensation_nm=450,
                        slope=.012,curvature=-.025,powers_by_state=powers,
                        standards_x=[-1,1,.5,0,-.5,-.75],order=order,maximum=cap)
            if "--export" in sys.argv and order==3:
                print(json.dumps(args))
                return
            if "--export" in sys.argv:
                continue
            result = solve(**args)
            coeff = list(map(F,result["coefficients"]))
            assert all(sum(a*F(x)**i for i,a in enumerate(coeff))==0 for x in args["standards_x"])
            values = []
            for sign in (1,-1):
                vector = sign*np.array(list(map(float,coeff)))
                same_counts(data,rays,point,vector)
                m = 1+np.polynomial.polynomial.polyval(x,vector)
                for k in range(order+1):
                    true = np.array([float(F(row[k])) for row in result["moments_by_state"]])
                    assert np.max(abs((w*m*x**k)@density-true))<1e-11
                pair = np.array([power(point,vector,n) for n in (12,16)])
                assert np.ptp(pair)<1e-9
                values.append(float(pair[-1,-1]))
            assert abs(np.mean(values)-baseline)<1e-9
            delta = abs(values[0]-values[1])/2
            print(order,cap,result["degree"],values,cap*abs(baseline)/delta,flush=True)


if __name__=="__main__":
    main()
