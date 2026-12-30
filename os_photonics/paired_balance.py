"""Conditional virtual balance of three paired apparent transmission readings."""
from fractions import Fraction
from math import ceil, floor

from .paired import limits, scalar


def _ranges(records,channel):
    low,probe,high = [limits(row[channel],row["error_"+channel]) for row in records]
    if low[1]>=probe[0] or probe[1]>=high[0]:
        return None
    return low,probe,high


def _null(data):
    low,probe,high = data
    # High reference weight that gives a zero residual for some readings.
    return ((probe[0]-low[1])/(high[1]-low[1]),
            (probe[1]-low[0])/(high[0]-low[0]))


def _imbalance(data,left,right):
    low,probe,high = data
    def difference(i,w):
        mixed = low[i]+w*(high[i]-low[i])
        return (probe[1-i]-mixed)/(probe[1-i]+mixed)
    return difference(1,right),difference(0,left)


def _commands(data,error,target):
    low,probe,high = data
    # Enforce the worst endpoint at both edges of the duty error interval.
    factor = (1-target)/(1+target)
    return (error+(factor*probe[1]-low[0])/(high[0]-low[0]),
            (probe[0]/factor-low[1])/(high[1]-low[1])-error)


def solve(*,source,kind,configuration_a,configuration_b,budget_source,rows,
          ticks,duty_error,max_imbalance):
    """Compare a virtual A null with B, then design a joint integer balance."""
    labels = source,configuration_a,configuration_b,budget_source
    if (not all(isinstance(v,str) and v.strip() for v in labels)
            or configuration_a==configuration_b or kind not in ("published","measured","synthetic")):
        raise ValueError("identify reading provenance, budgets and configurations")
    roles = ("low","probe","high")
    if (len(rows)!=3 or {r["role"] for r in rows}!=set(roles)
            or not all(isinstance(r["id"],str) and r["id"].strip() for r in rows)
            or len({r["id"] for r in rows})!=3 or any("split" in r for r in rows)):
        raise ValueError("assign distinct low, probe and high IDs without a training split")
    records = [next(r for r in rows if r["role"]==key) for key in roles]
    error,target = scalar(duty_error),scalar(max_imbalance)
    if (type(ticks) is not int or not 1<=ticks<=10**12 or
            not 0<=error<=Fraction(1,2) or not 0<=target<1):
        raise ValueError("invalid tick count, duty radius or imbalance limit")
    report = dict(source=source,kind=kind,configuration_a=configuration_a,
                  configuration_b=configuration_b,budget_source=budget_source,
                  ids=[r["id"] for r in records],ticks=ticks,
                  duty_error=duty_error,max_imbalance=max_imbalance)
    A,B = (_ranges(records,c) for c in ("A","B"))
    if A is None or B is None:
        return dict(report,status="unresolved_order")
    a,b = _null(A),_null(B)
    report.update(null_A=list(map(float,a)),null_B=list(map(float,b)),
                  common_null_possible=max(a[0],b[0])<=min(a[1],b[1]),
                  B_if_A_balanced=list(map(float,_imbalance(B,*a))))
    windows = [_commands(c,error,target) for c in (A,B)]
    low = max(error,*(l for l,h in windows))
    high = min(1-error,*(h for l,h in windows))
    first,last = ceil(ticks*low),floor(ticks*high)
    report.update(robust_duty=[float(low),float(high)] if low<=high else None,
                  robust_high_ticks=[first,last] if first<=last else None)

    # Worst positive imbalance decreases with weight, worst negative
    # magnitude increases. Evaluate the two integers around their crossing.
    start = ceil(error*ticks)
    stop = ticks-start
    if start>stop:
        return dict(report,status="no_valid_command")

    def signed(k):
        w = Fraction(k,ticks)
        x,y = (_imbalance(c,w-error,w+error) for c in (A,B))
        return max(x[1],y[1]),-min(x[0],y[0])

    left,right = start,stop
    while left<right:
        middle = (left+right)//2
        plus,minus = signed(middle)
        if plus>minus:
            left = middle+1
        else:
            right = middle
    worst,k = min((max(signed(i)),i) for i in (max(start,left-1),left))
    w = Fraction(k,ticks)
    status = "robust" if worst<=target else "tick_limit" if low<=high else "not_robust"
    return dict(report,status=status,high_ticks=k,worst_abs=float(worst),
                worst_exact=str(worst),
                imbalance_A=list(map(float,_imbalance(A,w-error,w+error))),
                imbalance_B=list(map(float,_imbalance(B,w-error,w+error))))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
