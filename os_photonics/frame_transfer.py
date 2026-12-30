"""Post-hoc minimum target error with a fixed training budget and shared port angles."""
from fractions import Fraction

from .relative_frames import _data, _number, _ratio, _spread, _test, compatible


def _rank_floor(points,left,right):
    best = (Fraction(0),None)
    for i,(a,b,c,d,e,f) in enumerate(points):
        for x,y,pair in ((a,b,"M12,M21"),(-f,e,"M43,M34")):
            lo,hi = ((y-r*x)/(1+r) for r in (left,right))
            if lo*hi>0 and min(abs(lo),abs(hi))>best[0]:
                best = min(abs(lo),abs(hi)),dict(index=i,pair=pair)
    return best


def _power_floor(points,left,right,tl,th):
    # p=(1-t)t/(t+K) decreases with K. At minimum K it decreases
    # throughout the interval if K(1-2t)-t² is nonpositive at its left end.
    k = _spread(max(left,min(right,Fraction(1))))
    if tl and k*(1-2*tl)<=tl*tl:
        p = (1-tl)*tl/(tl+k)
    elif th:
        p = (1-tl)*th/(th+k)
    else:
        p = Fraction(1)

    def required(row,error):
        a,b,_,d,e,f = (max(0,abs(v)-error) for v in row)
        return (max(left*a*a,b*b/right)+max(left*f*f,e*e/right))/p+d*d

    lo,hi,index = Fraction(0),Fraction(10),None
    for _ in range(44):
        mid = (lo+hi)/2
        degree,i = max((required(row,mid),i) for i,row in enumerate(points))
        if degree>1:
            lo,index = mid,i
        else:
            hi = mid
    return lo,index,p


def transfer(*,source,training,targets,training_error,crossed_reference,boxes=512):
    """Bracket uniform target correction over all training-compatible calibrations."""
    if (not 1<=len(targets)<=128 or any(len(row)!=6 for row in targets)
            or any(abs(_number(x))>10 for row in targets for x in row)):
        raise ValueError("expected 1–128 target rows of six normalized entries in [-10,10]")
    fit = compatible(source=source,spectra=training,entry_error=training_error,
                     crossed_reference=crossed_reference,boxes=boxes)
    report = dict(source=source,training_error=training_error,training_count=len(training),
                  crossed_reference=crossed_reference)
    if fit["status"]!="witness":
        return dict(report,status="training_"+fit["status"],reason=fit["reason"])

    pairs,rows = _data(training,_number(training_error))
    left,right = _ratio(pairs)
    low,high = map(_number,crossed_reference)
    points = [tuple(map(_number,row)) for row in targets]
    rank,pair = _rank_floor(points,left,right)
    power,index,pmax = _power_floor(points,left,right,low,high)
    floor = max(rank,power)
    report.update(pair_floor=float(rank),pair_driver=pair,power_floor=float(power),
                  power_index=index,product_ceiling=float(pmax),
                  ratio_exact=list(map(str,(left,right))))

    # Lower bounds cover the full domain. For the upper bound keep the
    # training witness and probe ratio and calibration endpoints. Accept
    # only complete replays, with the same geometry on both incidence sets.
    witness = fit["witness"]
    r,t,p = (Fraction(witness[key]) for key in ("ratio","crossed","product"))
    candidates = [(r,t,p)]
    for u in (left,right,r):
        for v in (low,high,t):
            if v:
                candidates.append((u,v,v*(1-v)/(v+_spread(u))))
    valid = [point for point in dict.fromkeys(candidates) if _test(pairs,rows,*point)]

    def replay(error):
        target_pairs,target_rows = _data(targets,error)
        for point in valid:
            model = _test(pairs+target_pairs,rows+target_rows,*point)
            if model:
                return model

    upper = floor
    model = replay(upper)
    if model is None:
        # This bisection refines only the upper bound. Failure to find
        # a witness in the finite candidate set never raises the floor.
        trial,upper = floor,Fraction(11)
        model = replay(upper)
        for _ in range(42):
            mid = (trial+upper)/2
            candidate = replay(mid)
            if candidate:
                upper,model = mid,candidate
            else:
                trial = mid
    return dict(report,status="bounded",target_entry=[float(floor),float(upper)],
                target_entry_exact=[str(floor),str(upper)],witness=model)


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(transfer(**json.load(sys.stdin)),allow_nan=False))
