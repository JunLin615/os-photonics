"""Exposure averages in a uniform column with a bath and an insulated end."""
from math import cos, exp, expm1, fsum, isfinite, pi
import json
import sys


def _modes(power_W, d, area, k, C, count):
    length = len(power_W)*d
    for j in range(count):
        b = (j+.5)*pi/length
        def mean(i):
            return (cos(b*i*d)-cos(b*(i+1)*d))/(b*d)
        value = fsum(p*mean(i) for i,p in enumerate(power_W) if p)
        yield k*b*b/C,2*value*mean(len(power_W)-1)/(length*area*k*b*b)


def _mean(rate,a,b,stop):
    # Split the rectangular exposure across switch-on and switch-off.
    left,right = max(a,0.),min(b,stop)
    value = 0.
    if right>left:
        dt = right-left
        value = dt+exp(-rate*left)*expm1(-rate*dt)/rate
    left = max(a,stop)
    if b>left:
        value -= (-expm1(-rate*stop))*exp(-rate*(left-stop))*expm1(-rate*(b-left))/rate
    return value/(b-a)


def bound(*,source,power_W,d_m,area_m2,k_W_mK,capacity_J_m3K,stop_s,
          windows_s,offset_s,gain,error_K,modes=128,panels=128):
    """Common clock and gain, separately bounded additive reading errors."""
    if (not isinstance(source,str) or not source.strip() or not 1<=len(power_W)<=256
            or not all(isfinite(x) and x>=0 for x in [*power_W,error_K])
            or not all(isfinite(x) and x>0 for x in
                       [fsum(power_W),d_m,area_m2,k_W_mK,capacity_J_m3K,stop_s])
            or type(modes) is not int or not 4<=modes<=512 or type(panels) is not int
            or not 1<=panels<=512 or len(windows_s)!=2):
        raise ValueError("invalid column or numerical budget")
    l,h = offset_s
    g,G = gain
    if not (isfinite(l) and l<=h and isfinite(h) and 0<g<=G and isfinite(G) and
            all(isfinite(a) and a<b and isfinite(b) for a,b in windows_s)):
        raise ValueError("invalid gain, clock or exposure")
    rows = list(_modes(power_W,d_m,area_m2,k_W_mK,capacity_J_m3K,modes))
    H = d_m*len(power_W)
    tail = 8*fsum(power_W)*H**3/(3*pi**4*area_m2*k_W_mK*d_m**2*modes**3)
    dt = (h-l)/panels
    scale = fsum(abs(c) for _,c in rows)
    pads = [tail+scale*dt/(2*(b-a)) for a,b in windows_s]
    readings = [[],[]]
    ratios = []
    for j in range(panels):
        t = l+(j+.5)*dt
        cells = []
        for i,(a,b) in enumerate(windows_s):
            y = fsum(c*_mean(rate,a+t,b+t,stop_s) for rate,c in rows)
            low,high = max(0.,y-pads[i]),y+pads[i]
            readings[i].extend([g*low-error_K,G*high+error_K])
            cells.append((low-error_K/g,high+error_K/g))
        if cells[1][0]>0 and cells[0][0]>=0:
            ratios.append([cells[0][0]/cells[1][1],cells[0][1]/cells[1][0]])
    return dict(source=source,tail_K=tail,pads_K=pads,
                readings_K=[[min(x),max(x)] for x in readings],
                ratio=[min(x for x,_ in ratios),max(y for _,y in ratios)]
                if len(ratios)==panels else None)


if __name__=="__main__":
    print(json.dumps(bound(**json.load(sys.stdin)),allow_nan=False))
