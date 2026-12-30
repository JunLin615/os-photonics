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


def _data(spectra,eps):
    pairs,rows = [],[]
    for row in spectra:
        a,b,c,d,e,f = map(_number,row)
        def box(x):
            return max(Fraction(-1),x-eps),min(Fraction(1),x+eps)
        pairs.extend([(box(a),box(b)),(box(-f),box(e))])
        rows.append((box(c),box(d)))
    return pairs,rows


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
    if any(abs(_number(x))>1+eps for row in spectra for x in row):
        return dict(report,status="excluded",reason="normalized entry")
    pairs,rows = _data(spectra,eps)
    ratio = _ratio(pairs)
    if ratio is None:
        return dict(report,status="unresolved",reason="positive finite frame ratio not established")
    if not ratio:
        return dict(report,status="excluded",reason="no common frame ratio")
    report["cosine_ratio"] = list(map(float,ratio))
    low,high = ratio
    least = _spread(max(low,min(high,Fraction(1))))
    most = max(map(_spread,ratio))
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


def _nearest(pair):
    return max(pair[0],min(Fraction(0),pair[1]))


def _spread(r):
    return (r-1)**2/(4*r)


def _test(pairs,rows,r,t,p):
    """Fixed geometry, exact diagonal mixtures in projected coordinates."""
    from math import acos, copysign
    if not 0<p<=min(r,1/r):
        return None
    h = 1-2*t-p
    if h*h != (1-p/r)*(1-p*r):
        return None
    models = []
    x,y = sqrt(float(p/r)),sqrt(float(p*r))
    for i,((cl,ch),(dl,dh)) in enumerate(rows):
        # A = D*x, B = F*x. Both paired readings constrain each one.
        projected = []
        for (a,b),(c,d) in pairs[2*i:2*i+2]:
            low,high = max(a,c/r),min(b,d/r)
            if low>high:
                return None
            projected.append(_nearest((low,high)))
        a,b = projected
        low,high = max(dl,(cl-h)/p),min(dh,(ch-h)/p)
        if low>high:
            return None
        z = _nearest((low,high))
        if r*(a*a+b*b)>p*(1-z*z):
            return None
        diagonal = [copysign(sqrt(float(v*v*r/p)),v) for v in (a,b)]
        models.append(dict(projected=list(map(str,(a,b,z))),
                           diagonal=diagonal+[float(z)]))
    angles = [degrees(acos(x))/2,(-1 if h<0 else 1)*degrees(acos(y))/2]
    return dict(angles_deg=angles,ratio=str(r),crossed=str(t),product=str(p),models=models)


def _possible(pairs,rows,rl,rh,tl,th):
    # p=(1-t)*t/(t+K). Bound the two factors separately.
    k0 = _spread(max(rl,min(rh,Fraction(1))))
    k1 = max(_spread(rl),_spread(rh))
    pl = (1-th)*tl/(tl+k1) if tl else Fraction(0)
    ph = (1-tl)*th/(th+k0)
    if not ph:
        return False
    for i,((cl,ch),(dl,dh)) in enumerate(rows):
        if 1-2*th-(1-dl)*ph>ch or 1-2*tl-(1-dh)*pl<cl:
            return False
        if pl:
            dl = max(dl,1-(1-cl-2*tl)/pl)
        if 1-ch-2*th>0:
            dh = min(dh,1-(1-ch-2*th)/ph)
        if dl>dh:
            return False
        used = sum(max(rl*_nearest(x)**2,_nearest(y)**2/rh) for x,y in pairs[2*i:2*i+2])
        if used>ph*(1-_nearest((dl,dh))**2):
            return False
    return True


def compatible(*,source,spectra,entry_error,crossed_reference,boxes=512):
    """Common-frame solution or exclusion with an independent ideal crossed share."""
    from collections import deque
    low,high = map(_number,crossed_reference)
    if not 0<=low<=high<=1 or type(boxes)!=int or not 1<=boxes<=8192:
        raise ValueError("expected crossed share bounds and a positive search budget up to 8192")
    result = compare(source=source,spectra=spectra,entry_error=entry_error)
    result.update(crossed_reference=crossed_reference,boxes=boxes,visited=0)
    if result["status"]!="not_excluded":
        return result
    pairs,rows = _data(spectra,_number(entry_error))
    left,right = _ratio(pairs)

    # At exactly zero relative angle we must have r=1. The maximum
    # p satisfying all c,d boxes maximizes the available power per row.
    if low==0 and left<=1<=right:
        one = Fraction(1)
        p = min([one]+[(1-cl)/(1-dh) for (cl,ch),(dl,dh) in rows if dh<1])
        model = _test(pairs,rows,one,Fraction(0),p)
        if model:
            return dict(result,status="witness",witness=model)
    pending = deque([(left,right,low,high)]) if high else deque()
    while pending and result["visited"]<boxes:
        rl,rh,tl,th = pending.popleft()
        result["visited"] += 1
        if not _possible(pairs,rows,rl,rh,tl,th):
            continue
        r,t = (rl+rh)/2,(tl+th)/2
        model = _test(pairs,rows,r,t,(1-t)*t/(t+_spread(r)))
        if model:
            return dict(result,status="witness",witness=model)
        if rl==rh and tl==th:
            continue
        if (rh-rl)*(high-low)>(th-tl)*(right-left) or tl==th:
            pending.extend(((rl,r,tl,th),(r,rh,tl,th)))
        else:
            pending.extend(((rl,rh,tl,t),(rl,rh,t,th)))
    if pending:
        return dict(result,status="unresolved",reason="search budget",remaining=len(pending))
    return dict(result,status="excluded",reason="no shared physical mixture")


if __name__=="__main__":
    import json
    import sys
    args = json.load(sys.stdin)
    method = compatible if "crossed_reference" in args else compare
    print(json.dumps(method(**args),allow_nan=False))
