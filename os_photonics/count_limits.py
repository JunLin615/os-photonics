"""Simultaneous fixed-design Poisson intervals for calibrated power fractions."""
import json
import math
import sys


def _deviance(count,mean):
    if not count:
        return mean
    if not mean:
        return math.inf
    d = (mean-count)/count
    if abs(d)<.001:
        return count*d*d*(.5+d*(-1/3+d*(.25+d*(-.2+d/6))))
    return count*(d-math.log1p(d)) if d>-1 else math.inf


def _edge(center,end,threshold,deviance):
    for _ in range(72):
        mid = (center+end)/2
        if deviance(mid)>threshold:
            end = mid
        else:
            center = mid
    return end


def _mean_interval(count, threshold):
    if count==0:
        return 0.,threshold
    def cost(mean):
        return _deviance(count,mean)
    upper = 2*(count+threshold)
    while cost(upper)<=threshold:
        upper *= 2
    return tuple(_edge(count,x,threshold,cost) for x in (0.,upper))


def _conditional(signal,reference,threshold):
    total = signal+reference
    if not total:
        return 0.,1.
    def cost(p):
        return _deviance(signal,total*p)+_deviance(reference,total*(1-p))
    return tuple(_edge(signal/total,x,threshold,cost) for x in (0.,1.))


def _stream_threshold(signal,reference,risk):
    # Uniform mixture over Bernoulli alternatives. Bound the probability
    # of the observed count under the MLE without large log-factorials.
    m = signal+reference
    peak = 0.
    if signal and reference:
        peak = min(0.,.5*math.log(m/(2*math.pi*signal*reference))+1/(12*m))
    return math.log((m+1)/risk)+peak


def _on_off(frame,threshold):
    required = {"id","count","reference_count","unit_ratio","stable_background",
                "signal_dark","reference_dark"}
    if set(frame)!=required or frame["stable_background"] is not True:
        raise ValueError("declare stable background and two raw dark exposures")
    threshold += math.log(4)

    def channel(n,off):
        if not isinstance(off,dict) or set(off)!={"count","duration_ratio"}:
            raise ValueError("expected raw dark count and off/on duration ratio")
        d,t = off["count"],off["duration_ratio"]
        if (type(d)!=int or not 0<=d<=10**12 or type(t) not in (int,float)
                or not 1e-9<=t<=1e9):
            raise ValueError("invalid raw dark count or duration ratio")
        a,b = _mean_interval(n,threshold)
        c,e = _mean_interval(d,threshold)
        low,high = max(0.,a-e/t),b-c/t
        return dict(on=[a,b],dark_on_scale=[c/t,e/t],
                    net=[low,high] if low<=high else None)

    signal = channel(frame["count"],frame["signal_dark"])
    reference = channel(frame["reference_count"],frame["reference_dark"])
    fraction = None
    if signal["net"] and reference["net"]:
        a,b = signal["net"]
        c,d = reference["net"]
        g,h = frame["unit_ratio"]
        low = a/d/h if d else (math.inf if a else 0.)
        high = min(1.,b/c/g) if c else 1.
        if low<=high:
            fraction = [low,high]
    return dict(frame=frame,signal=signal,reference=reference,fraction=fraction)


def solve(*,source,kind,frames,alpha,linear_poisson):
    """Bound F in E[count]=dark+scale*F using a fixed family of frames."""
    def number(x):
        return type(x) in (float,int) and math.isfinite(x)
    def pair(x):
        return (isinstance(x,(list,tuple)) and len(x)==2 and
                all(map(number,x)) and 0<=x[0]<=x[1])
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not number(alpha) or not 1e-12<=alpha<1 or linear_poisson is not True
            or not isinstance(frames,list) or not 1<=len(frames)<=4096):
        raise ValueError("declare source, kind, fixed linear Poisson frames and family error")
    threshold = math.log(2*len(frames)/alpha)
    result = []
    used = set()
    for frame in frames:
        key,n = frame["id"],frame["count"]

        if (not isinstance(key,str) or not key.strip() or key in used or
                type(n)!=int or not 0<=n<=10**12):
            raise ValueError("expected unique ID, raw count and ordered mean-count ranges")
        used.add(key)
        if "reference_count" in frame:
            ref,g = frame["reference_count"],frame.get("unit_ratio")
            if type(ref)!=int or not 0<=ref<=10**12 or not pair(g) or not g[0]>0:
                raise ValueError("expected raw reference count and positive unit ratio")
            if "stable_background" in frame:
                result.append(_on_off(frame,threshold))
                continue
            fields = {"id","count","reference_count","unit_ratio","independent_dark_free"}
            budget = threshold
            if "constant_mark_stream" in frame:
                if frame["constant_mark_stream"] is not True:
                    raise ValueError("require cumulative totals and constant channel probability")
                fields.add("constant_mark_stream")
                budget = _stream_threshold(n,ref,alpha/len(frames))
            if set(frame)!=fields or frame["independent_dark_free"] is not True:
                raise ValueError("require simultaneous independent dark-free counts and positive unit ratio")
            a,b = _conditional(n,ref,budget)
            low = a/(1-a)/g[1] if a<1 else math.inf
            high = min(1.,b/(1-b)/g[0]) if b<1 else 1.
            result.append(dict(frame=frame,signal_probability=[a,b],
                               fraction=[low,high] if low<=high else None))
            continue
        scale,dark = frame.get("scale_counts"),frame.get("dark_counts")
        if set(frame)!={"id","count","scale_counts","dark_counts"} or not pair(scale) or not scale[0]>0 or not pair(dark):
            raise ValueError("expected positive scale and nonnegative dark means")
        a,b = _mean_interval(n,threshold)
        low = max(0.,(a-dark[1])/scale[1])
        high = min(1.,(b-dark[0])/scale[0])
        result.append(dict(frame=frame,mean_counts=[a,b],
                           fraction=[low,high] if low<=high else None))
    return dict(source=source,kind=kind,alpha=alpha,rows=result,
                status="incompatible" if any(x["fraction"] is None for x in result) else "bounded")


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
