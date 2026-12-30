"""Transmission of a partially vignetted pupil constrained by a pilot line."""
from math import fsum, isfinite
import json
import sys


def bounds(*,source,target,pilot,max_lost_fraction,pilot_interval,shared_radial_mask,
           pilot_weight_error=0.,weight_source=None):
    """Each row is a pre-mask angular bin with incident and transmitted watts."""
    def real(x):
        return type(x) in (int,float) and isfinite(x)
    if (not isinstance(source,str) or not source.strip() or shared_radial_mask is not True
            or not real(max_lost_fraction) or not 0<=max_lost_fraction<1
            or not isinstance(pilot_interval,(list,tuple)) or len(pilot_interval)!=2
            or not all(map(real,pilot_interval)) or not 0<=pilot_interval[0]<=pilot_interval[1]<=1
            or not isinstance(target,list) or not isinstance(pilot,list)
            or not 1<=len(target)==len(pilot)<=1024):
        raise ValueError("declare a common mask, paired rows and a pilot transmission interval")

    if (not real(pilot_weight_error) or not 0<=pilot_weight_error<1 or
            (pilot_weight_error and (not isinstance(weight_source,str) or not weight_source.strip()))):
        raise ValueError("supply a relative pilot weight error below unity and its source")

    def read(rows):
        values = {}
        for row in rows:
            a,w,v = (row[k] for k in ("angle_deg","incident_W","transmitted_W"))
            if (not all(map(real,(a,w,v))) or not 0<=a<=90 or a in values or
                    not w>0 or not 0<=v<=w*(1+1e-12)):
                raise ValueError("expected unique angles and passive, illuminated rows")
            values[a] = (w,min(1.,v/w))
        total = fsum(w for w,_ in values.values())
        return values,total

    t,wt = read(target)
    p,wp = read(pilot)
    if t.keys()!=p.keys():
        raise ValueError("require identical angular samples")
    angles = list(t)
    w = [t[a][0]/wt for a in angles]
    u = [p[a][0]/wp for a in angles]
    x = [t[a][1] for a in angles]
    y = [p[a][1] for a in angles]
    if min(w+u)<1e-14:
        raise ValueError("unresolved bin weight")
    floor = 1-max_lost_fraction
    lo,hi = pilot_interval
    idx = range(len(w))

    def dot(a,b):
        return fsum(i*j for i,j in zip(a,b))

    def fill(cost):
        if max_lost_fraction==0:
            return [1.]*len(w)
        remain = floor
        mask = [0.]*len(w)
        for i in sorted(idx,key=cost.__getitem__):
            mask[i] = min(1.,remain/w[i])
            remain = max(0.,remain-w[i])
        return mask

    def record(m,weights=None):
        weights = weights if weights is not None else [1.]*len(m)
        flux = [u[i]*m[i]*weights[i] for i in idx]
        return dict(keep=m,retained=dot(w,m),pilot_weight_factors=weights,
                    fraction=fsum(w[i]*m[i]*x[i] for i in idx)/dot(w,m),
                    pilot=dot(flux,y)/fsum(flux))

    def endpoint(sign):
        cost = [sign*v for v in x]
        start = record(fill(cost))
        if abs(start["retained"]/floor-1)>1e-10:
            return {}
        if lo-1e-14<=start["pilot"]<=hi+1e-14:
            return dict(start,gap=0.)
        # One active pilot edge. g dot mask >= 0 is the violated inequality.
        nominal = [u[i]*(y[i]-lo if start["pilot"]<lo else hi-y[i]) for i in idx]
        # Maximize the violated constraint over independent pilot weights.
        # A continuous path from nominal to that corner reaches equality.
        factors = [1+pilot_weight_error if v>=0 else 1-pilot_weight_error for v in nominal]
        g = [a*b for a,b in zip(nominal,factors)]
        l,r = dot(nominal,start["keep"]),dot(g,start["keep"])
        if l<0<=r:
            weights = [1-l*(f-1)/(r-l) for f in factors]
            out = record(start["keep"],weights)
            if not lo-1e-11<=out["pilot"]<=hi+1e-11:
                return {}
            return dict(out,gap=0.)
        rate = [g[i]/w[i] for i in idx]
        best = fill([-v for v in rate])
        if dot(g,best)<-1e-13*dot(u,best):
            return None
        def penalized(lam):
            return fill([cost[i]-lam*rate[i] for i in idx])
        a,b = 0.,1.
        left,right = start["keep"],penalized(b)
        for _ in range(64):
            if dot(g,right)>=0:
                break
            a,b = b,b*2
            left,right = right,penalized(b)
        else:
            return {}
        for _ in range(72):
            mid = (a+b)/2
            m = penalized(mid)
            if dot(g,m)<0:
                a,left = mid,m
            else:
                b,right = mid,m
        l,r = dot(g,left),dot(g,right)
        if not l<0<=r:
            return {}
        m = [min(1.,max(0.,(r*i-l*j)/(r-l))) for i,j in zip(left,right)]
        out = record(m,factors)
        dual = fsum((w[i]*cost[i]-a*g[i])*left[i] for i in idx)/floor
        out["gap"] = abs(sign*out["fraction"]-dual)
        if (out["gap"]>1e-10 or not lo-1e-11<=out["pilot"]<=hi+1e-11 or
                abs(out["retained"]/floor-1)>1e-10):
            return {}
        return out

    low,high = endpoint(1),endpoint(-1)
    report = dict(source=source,angles_deg=angles,pilot_interval=pilot_interval,
                  max_lost_fraction=max_lost_fraction,pilot_weight_error=pilot_weight_error,
                  weight_source=weight_source)
    if low is None or high is None:
        return dict(report,status="incompatible")
    if not low or not high:
        return dict(report,status="unresolved")
    return dict(report,status="bounded",low=low,high=high,
                fraction=[max(0.,low["fraction"]-low["gap"]-1e-12),
                          min(1.,high["fraction"]+high["gap"]+1e-12)])


if __name__=="__main__":
    print(json.dumps(bounds(**json.load(sys.stdin)),allow_nan=False))
