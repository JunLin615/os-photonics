"""Finite spectral standards, #7 comment 8229726419."""
from fractions import Fraction as F
import json
import sys
import mpmath as mp
import numpy as np

from pupil_channel_budget import comb, calibration, capture, ctx, design, observation, read, request
from os_photonics.pupil_channel_hats import solve
from os_photonics.pupil_moment_channel import _pooled

KNOTS = [F(-1),F(-1,3),F(1,3),F(1)]


def average(q,l,r,slope,offset,*,moment=False,include_area=False):
    """Integrate the nominal and perturbed contrasts with affine weight."""
    p = [F(0),offset,slope] if moment else [offset,slope]
    slack = -np.convolve(q,q)
    slack[0] += 1
    omega = 1024*mp.pi

    def primitive(u):
        z = mp.mpf(str(u))
        e = mp.exp(1j*omega*z)
        osc = total = 0
        for k,c in enumerate(np.convolve(slack,p)):
            osc = (e*z**k-k*osc)/(1j*omega)
            total += mp.mpf(str(c))*(z**(k+1)/(k+1)-osc.real)/2
        return total

    nominal = sum(c*(r**(k+1)-l**(k+1))/(k+1) for k,c in enumerate(np.convolve(q,p)))
    shifted = float(nominal)-float(primitive(r)-primitive(l))/500
    grid = np.linspace(float(l),float(r),1+int(mp.ceil(512*(r-l))))
    t,w = np.polynomial.legendre.leggauss(16)
    half = np.diff(grid)[:,None]/2
    x = grid[:-1,None]+half*(t+1)
    y = np.polynomial.polynomial.polyval(x,list(map(float,q)))
    mass = (float(offset)+float(slope)*x)*half*w
    if moment:
        mass *= x
    area = sum(c*(r**(k+1)-l**(k+1))/(k+1) for k,c in enumerate(p))
    assert abs(float(area)-mass.sum())<1e-13
    assert abs(float(nominal)-np.sum(mass*y))<1e-13
    assert abs(shifted-np.sum(mass*(y-.002*(1-y*y)*np.sin(512*np.pi*x)**2)))<1e-13
    if include_area:
        return np.array([float(area),float(nominal),shifted])
    return np.array([float(nominal),shifted])


def responses(plan,width):
    rows = []
    for j,row in enumerate(plan["coefficients"]):
        q = list(map(F,row))
        if width:
            for x in [F(i,4) for i in range(-3,4)]+[F(33,512)]:
                rows.append((j,float(x),average(q,x-width/2,x+width/2,0,1/width)))
        else:
            for i,x in enumerate(KNOTS):
                peak = F(3) if abs(x)==1 else F(3,2)
                value = np.zeros(2)
                for y in KNOTS:
                    if abs(x-y)==F(2,3):
                        slope = peak/(x-y)
                        value += average(q,min(x,y),max(x,y),slope,-slope*y)
                rows.append((j,i,value))
    return rows+[("tail",None,[0.,0.])]


def counts(rows,budget,truth):
    rng = np.random.default_rng(14060+int(np.log10(budget)))
    level = budget/len(rows)
    for i,(state,pos,values) in enumerate(rows):
        y = values[truth]
        t,c,u,v = map(int,rng.poisson([level*(1+y)/2+300,level*(1-y)/2+500,3000,5000]))
        yield dict(id="r"+str(i),T=t,C=c,dark=dict(id="d"+str(i),T=u,C=v,duration_ratio=10))


def main():
    with ctx.workprec(112):
        model = calibration()
    plan = design(**model)
    _,_,point,_,_,_ = request(exact=True)
    with mp.workdps(60):
        delta = comb(plan,point)
        hats = responses(plan,None)
        bands = {f:responses(plan,F(f)/512) for f in (.0625,.5,1,4)}
    base = capture(model,plan,10**12)
    del base["cubic"],base["frames"]
    base.update(matched_hats=True,source="synthetic independent hat standards",
                knots=list(map(str,KNOTS)),powers=[list(map(str,point[j:8:2])) for j in (0,1)])
    for truth in (0,1):
        shift = truth*delta
        target = float(F(plan["nominal_contrast"]))+shift
        assert abs(target-sum(float(v)*hats[4*j+i][2][truth] for j in (0,1)
                              for i,v in enumerate(point[j:8:2])))<1e-13
        science = dict(observation(model,target,10**12,10),risk=.005)
        for budget in (10**8,10**10,10**12):
            frames = [dict(r,state=j,hat=i) for r,(j,i,_) in zip(counts(hats,budget,truth),hats)]
            if "--export" in sys.argv:
                if truth and budget==10**12:
                    print(json.dumps(dict(base,frames=frames,peak_error=.002)))
                    return
                continue
            for f,rows in bands.items():
                conflicts = []
                for r,(j,x,y) in zip(counts(rows,budget,truth),rows):
                    _,pair = _pooled([r],.005/len(rows),F(".99999"),F("1.00001"))
                    assert pair[0]<=y[truth]<=pair[1]
                    if not pair[0]<=y[0]<=pair[1]:
                        conflicts.append((j,x))
                print(json.dumps(dict(comb=truth,budget=budget,periods=f,conflicts=conflicts,
                                      held=sum(x==33/512 for _,x in conflicts))))
            for peak in (None,.002):
                fit = solve(**base,frames=frames,peak_error=peak)
                error = fit["contrast_error"]
                lo,hi = read(**science,contrast_error=error)["power_W"]
                print(json.dumps(dict(comb=truth,budget=budget,peak=peak,error=error,power_W=[lo,hi],
                                      covers=lo<=model["nominal_W"][0] and model["nominal_W"][1]<=hi,
                                      encloses=error[0]<=shift<=error[1],passes=lo>0 and hi-lo<1e-4)))


if __name__=="__main__":
    main()
