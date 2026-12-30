"""Tilted windows and an invisible perturbation across a source knot. #7 comment 8230850655."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import numpy as np

from pupil_channel_windows import blind, capture, design, samples, solve


def hidden(plan,powers):
    # Entire support inside a single cell for each registered resolution.
    q = list(map(F,plan["coefficients"][0]))
    assert sum(abs(c)*F(22,64)**k for k,c in enumerate(q))+20*F(1,4)**3<1
    h = np.convolve([F(0)]*3+[F(20)],np.convolve([1,-3,3,-1],[F(8,9),-4,4]))
    assert all(sum(c/(i+k+1) for i,c in enumerate(h))==0 for k in (0,1))
    density = [F(p)*d for p,d in zip(powers[0],(3,F(3,2),F(3,2),3))]
    # Only the change in slope at t=1/3 contributes.
    slope_jump = (density[1]-2*density[2]+density[3])*3/2
    knot = F(1,3)
    change = slope_jump/64**2*sum(c*((1-knot**(i+2))/(i+2)-knot*(1-knot**(i+1))/(i+1))
                                  for i,c in enumerate(h))
    z,w = np.polynomial.legendre.leggauss(8)
    t = np.r_[(z+1)/6,(z+2)/3]
    x = (t+21)/64
    y = 20*t**3*(1-t)**3*((2*t-1)**2-1/9)
    weight = np.r_[w/6,w/3]
    assert abs(weight@y)<1e-15 and abs(weight@(t*y))<1e-15
    value = weight@(y*np.interp(x,[-1,-1/3,1/3,1],list(map(float,density))))/64
    assert change and abs(value-float(change))<1e-17
    return float(change)


def means(plan,n,tilts):
    z,w = np.polynomial.legendre.leggauss(8)
    t = (z+1)/2
    bump = 20*t**3*(1-t)**3*(2*t-1)
    for j,row in enumerate(plan["coefficients"]):
        q = list(map(float,map(F,row)))
        for i in range(n):
            a,b = 2*i/n-1,2*(i+1)/n-1
            assert not any(21/64<x<22/64 or -1/64<x<0 for x in (a,b))
            for s in tilts:
                qx = np.polynomial.polynomial.polyval(a+(b-a)*t,q)
                ref = w@(qx*(1+s*z))/2
                delta = 0
                if j==0 and b==0:
                    u = ((t-1)/64-a)/(b-a)
                    delta = w@(bump*(1+s*(2*u-1)))/(128*(b-a))
                    assert abs(delta-s/(63*(64*(b-a))**2))<1e-15
                yield j,[a,b],[ref,ref+delta],s


def main():
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    raw = json.loads(path.read_text())["calibration"]
    template = {k:v for k,v in raw.items() if k not in
                ("response","matched_hats","peak_error","slope","shared_slope","panels")}
    template.update(source="synthetic point and ramp windows",affine_windows=True,curvature=1.25)
    plan = design(**template["model"])
    shifts = [fn(plan,template["powers"]) for fn in (blind,hidden)]
    for n in (16,128):
        for tilts in ([0],[1],[-1,1]):
            values = list(means(plan,n,tilts))
            for budget in (10**8,10**12):
                count = 2*n+5+len(values)
                level = budget/count
                case = samples(template,plan,n,0,level)
                for r in case["frames"]:
                    x = r["x"]
                    if x is not None:
                        assert not (21/64<x<22/64 or -1/64<x<0)
                for truth in (0,1):
                    bands = [dict(r,tilt=s) for r,(*_,s) in zip(
                        capture([v[:3] for v in values],budget,level,truth),values)]
                    assert len(bands)+len(case["frames"])==count
                    data = dict(case,bands=bands)
                    if "--export" in sys.argv:
                        if n==128 and budget==10**12 and len(tilts)==2 and truth:
                            print(json.dumps(data))
                            return
                        continue
                    out = solve(**data)
                    rows = out["bands"]
                    active = [r["observed"] for r,b in zip(rows,bands)
                              if b["state"]==0 and b["window"][1]==0]
                    print(json.dumps(dict(n=n,budget=budget,tilts=tilts,bump=truth,
                                          contrast_shifts=shifts,status=out["status"],
                                          floor=out["curvature_min"],active=active,
                                          nonzero=sum(l>0 or h<0 for l,h in active),
                                          conflicts=sum(r["conflict"] for r in rows))),flush=True)


if __name__=="__main__":
    main()
