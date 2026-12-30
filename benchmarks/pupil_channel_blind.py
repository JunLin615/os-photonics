"""Five-line blind perturbation, #7 comment 8229206167. Synthetic only."""
from fractions import Fraction as F
import json
import numpy as np

from os_photonics.pupil_gauge import _bernstein
from os_photonics.pupil_moments import _moment
from pupil_channel_lines import calibration, capture, ctx, design, observation, read, solve
from pupil_gauge import densities, request


def blind_integral(plan):
    """Exact change per unit amplitude and an independent numerical integral."""
    _,_,point,_,_,_ = request(exact=True)
    knots = [F(-1),F(-1,3),F(1,3),F(1)]
    # Three panels, 10 Gauss points each for the degree-17 integrand.
    t,w = np.polynomial.legendre.leggauss(10)
    x = np.concatenate([(t+i)/3 for i in (-2,0,2)])
    weights = densities(24*x,np.array(list(map(float,point))))*np.tile(8*w,3)[:,None]
    total = F(0)
    for state,row in enumerate(plan["coefficients"]):
        q = list(map(F,row))
        assert max(map(abs,_bernstein(q,64)))<=1
        # |q| + |a|(1-q²)h² <= |q| + (1-|q|) for |a|<=1/2,
        # since each factor of h on [-1,1] has magnitude <=1.
        h = [F(0),F(1,4),F(0),F(-5,4),F(0),F(1)]
        slack = -np.convolve(q,q)
        slack[0] += 1
        delta = np.convolve(slack,np.convolve(h,h))
        for i in range(-2,3):
            assert sum(v*F(i,2)**k for k,v in enumerate(delta))==0
        exact = sum(p*c*_moment(knots,i,k) for i,p in enumerate(point[state:8:2])
                    for k,c in enumerate(delta))
        y = np.polynomial.polynomial.polyval(x,list(map(float,q)))
        direct = weights[:,state]@((1-y*y)*(x*(x*x-1)*(x*x-.25))**2)
        assert abs(float(exact)-direct)<1e-14
        total += exact
    return total


def main():
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    level = 10**12
    case = capture(model,plan,level)
    # Deliberately fit a cubic to unchanged standards even for noncubic truth.
    fitted = solve(**case)
    assert fitted["status"]=="outer_only"
    change = blind_integral(plan)
    for a in map(F,("0","-.01",".01","-.1",".1","-.5",".5")):
        value = float(F(plan["nominal_contrast"])+a*change)
        args = dict(observation(model,value,level,10),risk=.005)
        for method in ("uniform","weighted"):
            result = read(**args,contrast_error=fitted[method])
            lo,hi = result["power_W"]
            low,high = model["nominal_W"]
            print(json.dumps(dict(a=str(a),shift=float(a*change),method=method,
                                  calibration_error=fitted[method],pooled=result["pooled"],
                                  blocked=result["blocked"],power_W=[lo,hi],
                                  covers=lo<=low and high<=hi,disjoint=hi<low or lo>high,
                                  negative=hi<0,positive=lo>0,narrow=hi-lo<1e-4)))


if __name__=="__main__":
    main()
