"""Simultaneous fixed-design Poisson intervals for calibrated power fractions."""
import json
import math
import sys


def _mean_interval(count, threshold):
    if count==0:
        return 0.,threshold
    # The exponent n log(n/mu) + mu - n is convex in mu.
    def outside(mean):
        if not mean:
            return True
        d = (mean-count)/count
        if abs(d)<.001:
            exponent = count*d*d*(.5+d*(-1/3+d*(.25+d*(-.2+d/6))))
        else:
            exponent = count*(d-math.log1p(d)) if d>-1 else math.inf
        return exponent>threshold

    def edge(end):
        inside = float(count)
        for _ in range(72):
            mid = (inside+end)/2
            if outside(mid):
                end = mid
            else:
                inside = mid
        return end
    upper = 2*(count+threshold)
    while not outside(upper):
        upper *= 2
    return edge(0.),edge(upper)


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
        scale,dark = frame["scale_counts"],frame["dark_counts"]
        if (not isinstance(key,str) or not key.strip() or key in used or
                type(n)!=int or not 0<=n<=10**12 or not pair(scale) or not scale[0]>0
                or not pair(dark)):
            raise ValueError("expected unique ID, raw count and ordered mean-count ranges")
        used.add(key)
        a,b = _mean_interval(n,threshold)
        low = max(0.,(a-dark[1])/scale[1])
        high = min(1.,(b-dark[0])/scale[0])
        result.append(dict(frame=frame,mean_counts=[a,b],
                           fraction=[low,high] if low<=high else None))
    return dict(source=source,kind=kind,alpha=alpha,rows=result,
                status="incompatible" if any(x["fraction"] is None for x in result) else "bounded")


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
