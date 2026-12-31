"""Positive tensor gain priors and observation strips for named instruments."""
from bisect import bisect_right
from functools import lru_cache
from math import comb, fsum, nextafter, inf

from .finite_aperture import _number


def register(specs):
    meters = {}
    for name,spec in specs.items():
        a,b = spec["range_nm"]
        duration = spec["duration_s"]
        grid = spec["controls"]
        if (not name.strip() or not all(map(_number,(a,b,duration))) or not 0<a<b
                or duration<=0 or not grid or not grid[0] or any(len(r)!=len(grid[0]) for r in grid)):
            raise ValueError("expected a named instrument with a rectangular control net")
        bounds = [pair for row in grid for pair in row]
        for x,y in bounds:
            if not _number(x) or not _number(y) or not 0<x<=y:
                raise ValueError("positive ordered gain controls required")
        meters[name] = dict(duration_s=duration,range_nm=[a,b],shape=[len(grid),len(grid[0])],
                            bounds=bounds,strips=[])
    if not meters:
        raise ValueError("register at least one instrument")
    groups = {}
    for name,spec in sorted(specs.items()):
        if "reference" not in spec:
            continue
        ref = spec["reference"]
        key = ref["id"]
        if ("offset" in ref)==("offset_knots" in ref):
            raise ValueError("register exactly one constant or time-varying reference")
        times = []
        if "offset_knots" in ref:
            knots = ref["offset_knots"]
            times = [t for t,x,y in knots]
            if (len(times)<2 or not all(map(_number,times)) or times[0]<0 or
                    any(a>=b for a,b in zip(times,times[1:]))):
                raise ValueError("strictly increasing nonnegative reference times required")
            offsets = [[x,y] for t,x,y in knots]
        else:
            offsets = [list(ref["offset"])]
        if (not isinstance(key,str) or not key.strip() or
                any(not all(map(_number,(x,y))) or x>y or
                    any(a+x<=0 or not _number(b+y) for a,b in meters[name]["bounds"])
                    for x,y in offsets)):
            raise ValueError("require named reference with ordered offsets and positive effective gain")
        if key not in groups:
            groups[key] = dict(bounds=offsets.copy(),strips=[])
            if times:
                groups[key]["times_s"] = times
        group = groups[key]
        if group.get("times_s",[])!=times or group["bounds"][:len(offsets)]!=offsets:
            raise ValueError("shared reference offset priors disagree")
        meter = meters[name]
        meter.update(reference=key,start=len(group["bounds"]))
        group["bounds"].extend(meter.pop("bounds"))
        del meter["strips"]
    return dict(meters=meters,groups=groups) if groups else dict(meters=meters)


@lru_cache(512)
def _basis(m,n,t,x):
    def weights(size,z):
        return [comb(size-1,i)*z**i*(1-z)**(size-1-i) for i in range(size)]
    return tuple(a*b for a in weights(m,t) for b in weights(n,x))


def setting(state,row):
    name = row.get("instrument")
    if name not in state["meters"]:
        raise ValueError("unknown instrument")
    meter = state["meters"][name]
    a,b = meter["range_nm"]
    l,h = row["range_nm"]
    t = row["time_s"]
    if (not all(map(_number,(l,h,t))) or not a<=l<=h<=b or not 0<=t<=meter["duration_s"]):
        raise ValueError("setting outside instrument domain")
    w = _basis(*meter["shape"],t/meter["duration_s"],((l-a)+(h-l)/2)/(b-a))
    if "reference" not in meter:
        return meter,w
    # Group vector = shared additive correction followed by local control nets.
    group = state["groups"][meter["reference"]]
    i = meter["start"]
    shared = [1.]
    if "times_s" in group:
        times = group["times_s"]
        if not times[0]<=t<=times[-1]:
            raise ValueError("outside time-varying reference domain")
        j = min(len(times)-2,bisect_right(times,t)-1)
        f = (t-times[j])/(times[j+1]-times[j])
        shared = [0.]*len(times)
        shared[j:j+2] = [1-f,f]
    return group,tuple(shared)+(0.,)*(i-len(shared))+w+(0.,)*(len(group["bounds"])-i-len(w))


def _range(weights,bounds):
    return [fsum(w*p[i] for w,p in zip(weights,bounds)) for i in (0,1)]


def project(state,row):
    meter,w = setting(state,row)
    low,high = _range(w,meter["bounds"])
    # For each strip use gain = c*observed_gain + (w-c*v).controls.
    # Box support is piecewise linear in c with breakpoints w_i/v_i.
    for v,x,y in meter["strips"]:
        if tuple(v)==w:
            low,high = max(low,x),min(high,y)
            continue
        for c in {i/j for i,j in zip(w,v) if i and j}:
            d = [i-c*j for i,j in zip(w,v)]
            lower = fsum(z*p[z<0] for z,p in zip(d,meter["bounds"]))
            upper = fsum(z*p[z>0] for z,p in zip(d,meter["bounds"]))
            low,high = max(low,c*x+lower),min(high,c*y+upper)
    return [low,high]


def constrain(state,row,limits):
    meter,w = setting(state,row)
    strips = meter["strips"]+[[list(w),*limits]]
    bounds = [list(p) for p in meter["bounds"]]
    # Keep strips even if one pass cannot narrow individual controls.
    for _ in range(3):
        changed = False
        for v,x,y in strips:
            a,b = _range(v,bounds)
            if a>y or b<x:
                return None
            for i,z in enumerate(v):
                if not z:
                    continue
                l,h = bounds[i]
                pair = [max(l,nextafter(h+(x-b)/z,-inf)),min(h,nextafter(l+(y-a)/z,inf))]
                if pair[0]>pair[1]:
                    return None
                if pair!=bounds[i]:
                    bounds[i] = pair
                    changed = True
        if not changed:
            break
    key = row["instrument"]
    modified = dict(meter,bounds=bounds,strips=strips)
    if "reference" in state["meters"][key]:
        groups = dict(state["groups"])
        groups[state["meters"][key]["reference"]] = modified
        return dict(state,groups=groups)
    meters = dict(state["meters"])
    meters[key] = modified
    return dict(state,meters=meters)
