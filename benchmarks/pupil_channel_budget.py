"""Fixed expected line counts and a comb invisible at every line, #7 8229589833."""
from fractions import Fraction as F
import json
import mpmath as mp
import numpy as np

from pupil_channel_smooth import (blind_integral, calibration, capture, ctx, design, limit,
                                  observation, read, request, samples, solve)
from pupil_gauge import densities
from os_photonics.pupil_channel_lines import _value_at


def comb(plan,point):
    """Integrate the 1024 periods analytically and by panel quadrature."""
    t,w = np.polynomial.legendre.leggauss(16)
    grid = np.unique(np.r_[np.arange(-512,513)/512,-1/3,1/3])
    width = np.diff(grid)[:,None]
    x = (grid[:-1,None]+width*(t+1)/2).ravel()
    masses = densities(24*x,np.array(list(map(float,point))))*(12*width*w).ravel()[:,None]
    knots = [-1,-F(1,3),F(1,3),1]
    omega = 1024*mp.pi
    change = 0
    for j,row in enumerate(plan["coefficients"]):
        q = list(map(F,row))
        slack = -np.convolve(q,q)
        slack[0] += 1
        assert .002*float(slack[0])*float(omega)**2/2>1.25
        integral = 0
        density = [p*d for p,d in zip(point[j:8:2],(3,F(3,2),F(3,2),3))]
        for i,(l,r) in enumerate(zip(knots,knots[1:])):
            slope = (density[i+1]-density[i])/(r-l)
            poly = np.convolve(slack,[density[i]-l*slope,slope])
            def primitive(u):
                z = mp.mpf(str(u))
                e = mp.exp(1j*omega*z)
                osc = total = 0
                for k,c in enumerate(poly):
                    osc = (e*z**k-k*osc)/(1j*omega)
                    total += mp.mpf(str(c))*(z**(k+1)/(k+1)-osc.real)/2
                return total
            integral += primitive(r)-primitive(l)
        y = np.polynomial.polynomial.polyval(x,list(map(float,q)))
        direct = masses[:,j]@((1-y*y)*np.sin(512*np.pi*x)**2)
        assert abs(direct-float(integral))<1e-13
        change -= integral/500
    return float(change)


def global_conflict(plan,frames,counts):
    # M=0 implies an affine error. All intermediate error intervals
    # must intersect chords interpolating the two endpoint boxes.
    for j in (0,1):
        q = list(map(F,plan["coefficients"][j]))
        rows = {}
        for row in frames:
            if row["state"]==j:
                x = F(row["x"])
                rows[x] = [F(str(v))-_value_at(q,x) for v in counts[row["id"]]]
        for x,(lo,hi) in rows.items():
            a,b = [((1-x)*l+(1+x)*r)/2 for l,r in zip(rows[-1],rows[1])]
            if lo>b or hi<a:
                return True
    return False


def main():
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    change = blind_integral(plan)
    _,_,point,_,_,_ = request(exact=True)
    with mp.workdps(60):
        unseen = comb(plan,point)
    M = limit(plan)
    assert M==1.25
    base = capture(model,plan,10**12)
    del base["cubic"]
    base.update(curvature=M,source="fixed expected photon counts",knots=[-1,"-1/3","1/3",1],
                powers=[list(map(str,point[j:8:2])) for j in (0,1)])
    target = float(F(plan["nominal_contrast"]))
    for n in (16,32,64,128,256):
        for budget in (10**10,10**12,10**13):
            level = budget/(2*n+5)
            for a in (0,-.5,.5):
                case = samples(base,plan,n,a,level)
                assert len(case["frames"])==2*n+5
                assert all((512*r["x"]).is_integer() for r in case["frames"] if r["x"] is not None)
                fit = solve(**case)
                bad = solve(**dict(case,curvature=0))
                # The comb has exactly the same line means as a=0.
                truths = [(str(a),float(a*change))]
                if not a:
                    truths.append(("comb",unseen))
                for label,shift in truths:
                    row = dict(truth=label,shift=shift,n=n,budget=budget,level=level,
                               chord_radius=(1+case["maximum"])*M/(2*n*n)*float(sum(point[:8])),
                               zero_local=bad["status"],status=fit["status"])
                    if fit["status"]=="outer_only":
                        row["zero_global"] = global_conflict(plan,case["frames"],fit["counts"])
                        args = dict(observation(model,target+shift,10**12,10),risk=.005)
                        error = fit["contrast_error"]
                        lo,hi = read(**args,contrast_error=error)["power_W"]
                        row.update(error=error,power_W=[lo,hi],positive=lo>0,negative=hi<0,
                                   narrow=hi-lo<1e-4,encloses=error[0]<=shift<=error[1],
                                   covers=lo<=model["nominal_W"][0] and model["nominal_W"][1]<=hi)
                    print(json.dumps(row),flush=True)


if __name__=="__main__":
    main()
