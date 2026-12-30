"""Transverse angular spectrum challenge of the rigid strip. #7 8236299966."""
import json
from strip_y import angular_returns, LINES, paths


def metrics(t):
    y = [x*w*eta for x,(w,_,_,_,eta) in zip(t,LINES)]
    return dict(T=t, share=y[0]/sum(y), signal=(t[1]+t[2])/2)


def study():
    lines = [(w,a,p,left,eta) for (w,a,p,_,eta),left in zip(LINES,(0.,.5,1.))]
    for depth in (500381.30,500000.,500100.):
        rigid = metrics([sum(paths(line,depth,0.,8)).real for line in lines])
        for waist in (500,5000,50000):
            for rotate in (False,True):
                coarse,fine = [metrics([angular_returns(line,depth,waist,panels=n,rotate=rotate)[0]
                                        for line in lines]) for n in (8,16)]
                delta = max(abs(coarse[k]-fine[k]) for k in ("share","signal"))
                yield dict(depth_nm=depth,waist_nm=waist,rotate=rotate,rigid=rigid,coarse=coarse,
                           fine=fine,change=delta,stable=delta<=1e-5,
                           within=fine["share"]<=.08 and fine["signal"]>=.70)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
