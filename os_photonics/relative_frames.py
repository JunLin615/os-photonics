"""Necessary relative roll bounds for rotated diagonal Mueller mixtures."""
from fractions import Fraction
from math import atan2, degrees, isfinite, sqrt


def _number(x):
    if type(x) not in (float,int) or not isfinite(x):
        raise ValueError("expected a finite number")
    return Fraction(str(x))


def _ratio(pairs):
    # Need y = r*x with one finite positive r. Require the data to
    # establish this sign without assuming a small absolute roll.
    if not any((x[0]>0 and y[0]>0) or (x[1]<0 and y[1]<0) for x,y in pairs):
        return None
    low,high = Fraction(0),None
    for (a,b),(c,d) in pairs:
        for slope,limit in ((a,d),(-b,-c)):
            if slope>0:
                high = min(high,limit/slope) if high is not None else limit/slope
            elif slope<0:
                low = max(low,limit/slope)
            elif limit<0:
                return ()
    return (low,high) if low<=high else ()


def _root(k,c,d):
    # Bracket the larger root of (1+d)t² + (c-d+2k)t - k(1-c).
    # The value is nonpositive at zero and nonnegative at one.
    # k=0 can also leave a root at zero. A negative c-d then requires
    # t >= (d-c)/(1+d) by nonnegative sin²(input+output).
    lo,hi = Fraction(0),Fraction(1)
    if not k and c==d==-1:
        return lo,hi  # identity for arbitrary opposite rotations
    for _ in range(64):
        t = (lo+hi)/2
        if t*(c-d+(1+d)*t) >= k*(1-c-2*t):
            hi = t
        else:
            lo = t
    return lo,hi


def _angle(t):
    return degrees(atan2(sqrt(float(t)),sqrt(float(1-t))))


def compare(*,source,spectra,entry_error,relative_deg=None):
    """Screen shared port rotations without selecting an absolute orientation."""
    eps = _number(entry_error)
    if (not isinstance(source,str) or not source.strip() or eps<0
            or not 1<=len(spectra)<=128 or any(len(r)!=6 for r in spectra)):
        raise ValueError("expected sourced normalized six-entry rows and nonnegative error")
    if relative_deg is not None:
        if (not relative_deg or any(not -90<=_number(l)<=_number(h)<=90
                                    for l,h in relative_deg)):
            raise ValueError("expected relative roll arcs within [-90,90] degrees")
    report = dict(source=source,entry_error=entry_error,relative_deg=relative_deg)
    pairs,rows = [],[]
    for row in spectra:
        a,b,c,d,e,f = points = list(map(_number,row))
        if any(abs(x)>1+eps for x in points):
            return dict(report,status="excluded",reason="normalized entry")
        def box(x):
            return max(Fraction(-1),x-eps),min(Fraction(1),x+eps)
        pairs.extend([(box(a),box(b)),(box(-f),box(e))])
        rows.append((box(c),box(d)))
    ratio = _ratio(pairs)
    if ratio is None:
        return dict(report,status="unresolved",reason="positive finite frame ratio not established")
    if not ratio:
        return dict(report,status="excluded",reason="no common frame ratio")
    report["cosine_ratio"] = list(map(float,ratio))
    def spread(r):
        return (r-1)**2/(4*r)
    low,high = ratio
    least = spread(max(low,min(high,Fraction(1))))
    most = max(map(spread,ratio))
    floors,ceilings = [],[]
    for i,((cl,ch),(dl,dh)) in enumerate(rows):
        floors.append(_root(least,ch,dl)[0])
        cap = _root(most,cl,dh)[1]
        # a*b - e*f = (D² + F²)xy <= (1+d)(1-c-2t).
        power = Fraction(0)
        for x,y in pairs[2*i:2*i+2]:
            power += max(0,min(a*b for a in x for b in y))
        if dh==-1:
            if power>0:
                return dict(report,status="excluded",reason="diagonal power",index=i)
        else:
            cap = min(cap,(1-cl-power/(1+dh))/2)
        ceilings.append(cap)
    lo,hi = max(floors),min(ceilings)
    report.update(lower_index=floors.index(lo),upper_index=ceilings.index(hi))
    if lo>hi:
        return dict(report,status="excluded",reason="no common relative roll")
    a,b = _angle(lo),_angle(hi)
    report["relative_outer_deg"] = [[-b,-a],[a,b]] if a else [[-b,b]]
    if relative_deg is not None:
        if not any(max(x,l)<=min(y,h)+1e-10 for x,y in report["relative_outer_deg"]
                   for l,h in relative_deg):
            return dict(report,status="excluded",reason="relative calibration")
    return dict(report,status="not_excluded")


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
