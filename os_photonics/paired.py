"""Bound an empirical transfer between paired instrument configurations."""
from fractions import Fraction
import json
import math
import sys


def scalar(x):
    if type(x) not in (int,float) or not math.isfinite(x):
        raise ValueError("finite real value required")
    return Fraction(str(x))


def interval(pair):
    lo,hi = map(scalar,pair)
    if lo>hi:
        raise ValueError("inverted bounds")
    return lo,hi


def limits(value,error):
    x,d = scalar(value),scalar(error)
    if d<0 or x+d<0 or x-d>1:
        raise ValueError("incompatible passive reading or negative error")
    return max(0,x-d),min(1,x+d)


def vertices(lines,choose,g0,g1):
    best = {}
    for c,m in lines:
        best[m] = choose(c,best.get(m,c))
    slopes = sorted(best)
    if choose is min:
        slopes.reverse()
    hull = []
    for m in slopes:
        while hull:
            start,old = hull[-1]
            cross = (best[old]-best[m])/(m-old)
            if cross>start:
                break
            hull.pop()
        if not hull:
            hull.append((g0,m))
        elif cross<=g1:
            hull.append((cross,m))
    for g,m in hull:
        yield g,best[m]+m*g
    m = hull[-1][1]
    yield g1,best[m]+m*g1

def common_drift(low,high,g0,g1,holdout):
    """Add one signed readout drift after passive held-out predictions."""
    # At fixed gain the training offset and the shifted test offset
    # each occupy an interval. Project their difference onto the drift axis.
    floor,ceiling = [],[]
    for u,v,i in low:
        for x,y,j in high:
            slope = v-y
            if i>j:
                floor.append((u-x,slope))
            elif j>i:
                ceiling.append((x-u,-slope))
            elif slope>0:
                g1 = min(g1,(x-u)/slope)
            elif slope<0:
                g0 = max(g0,(x-u)/slope)
            elif u>x:
                return None
    if g0>g1:
        return None
    g_left,left = min(vertices(floor,max,g0,g1),key=lambda p:p[1])
    g_right,right = max(vertices(ceiling,min,g0,g1),key=lambda p:p[1])
    # A corrected observation must itself intersect [0,1].
    lo = max(left,max(b-1 for _,a,h,b,k in holdout))
    hi = min(right,min(k for _,a,h,b,k in holdout))
    if lo>hi:
        return None
    target = min(hi,max(lo,Fraction(0)))
    weight = (target-left)/(right-left) if right>left else Fraction(0)
    gain = g_left+weight*(g_right-g_left)
    offset = max(u+v*gain-i*target for u,v,i in low)
    assert offset<=min(x+y*gain-j*target for x,y,j in high)
    return dict(range=[float(lo),float(hi)],nearest_zero=float(target),
                witness=dict(gain=float(gain),offset=float(offset)))


def joint_gap(lower,upper,g0,g1,holdout):
    """Minimum common extra held-out B half-width, with passivity retained."""
    if not holdout:
        return None
    low = [(u,v,0) for u,v in lower]
    high = [(x,y,0) for x,y in upper]
    for _,a,h,b,k in holdout:
        low.extend([(0,-h,0),(b,-h,1)])
        high.extend([(1,-a,0),(k,-a,1)])
    # Every lower offset line must be below every upper one.
    # The slack coefficient is zero, one or two per comparison.
    costs = [(Fraction(0),Fraction(0))]
    for u,v,i in low:
        for x,y,j in high:
            slope = v-y
            if i+j:
                costs.append((Fraction(u-x)/(i+j),Fraction(slope)/(i+j)))
            elif slope>0:
                g1 = min(g1,(x-u)/slope)
            elif slope<0:
                g0 = max(g0,(x-u)/slope)
            elif u>x:
                return dict(status="no_passive_prediction",extra_B=None)
    if g0>g1:
        return dict(status="no_passive_prediction",extra_B=None)
    g,gap = min(vertices(costs,max,g0,g1),key=lambda item:item[1])
    offset = max(u+v*g-i*gap for u,v,i in low)
    assert offset<=min(x+y*g+j*gap for x,y,j in high)
    return dict(status="excluded" if gap else "compatible",extra_B=float(gap),
                common_B_drift=common_drift(low,high,g0,g1,holdout),
                witness=dict(gain=float(g),offset=float(offset)))


def solve(*,source,configuration_a,configuration_b,budget_source,kind,rows,
          gain_range,offset_range):
    """Fit B = gain*A + offset on interval data, keeping holdouts separate."""
    labels = source,configuration_a,configuration_b,budget_source
    if not all(isinstance(x,str) and x.strip() for x in labels) or configuration_a==configuration_b:
        raise ValueError("identify the source, budget and two configurations")
    if kind not in ("published","measured","synthetic") or not 1<=len(rows)<=256:
        raise ValueError("declare reading provenance and 1 to 256 rows")
    g0,g1 = interval(gain_range)
    b0,b1 = interval(offset_range)
    if g0<0:
        raise ValueError("require nonnegative gain")
    seen = set()
    lower,upper = [(b0,0)],[(b1,0)]
    holdout = []
    for row in rows:
        key = row["id"]
        if not isinstance(key,str) or not key.strip() or key in seen:
            raise ValueError("supply unique row IDs")
        seen.add(key)
        a,h = limits(row["A"],row["error_A"])
        b,k = limits(row["B"],row["error_B"])
        if row["split"]=="fit":
            lower.append((b,-h))
            upper.append((k,-a))
        elif row["split"]=="holdout":
            holdout.append((key,a,h,b,k))
        else:
            raise ValueError("assign fit or holdout explicitly")
    if len(lower)<2:
        raise ValueError("no training rows")
    # Every lower offset constraint must lie below every upper one.
    basis = dict(source=source,kind=kind,budget_source=budget_source,
                 configuration_a=configuration_a,configuration_b=configuration_b,
                 fit_ids=[r["id"] for r in rows if r["split"]=="fit"])
    for u,v in lower:
        for x,y in upper:
            slope = v-y
            if slope>0:
                g1 = min(g1,(x-u)/slope)
            elif slope<0:
                g0 = max(g0,(x-u)/slope)
            elif u>x:
                return dict(basis,status="excluded",holdout=[])
            if g0>g1:
                return dict(basis,status="excluded",holdout=[])

    # Extrema occur at the ends or switches of the offset envelopes.
    low = list(vertices(lower,max,g0,g1))
    high = list(vertices(upper,min,g0,g1))
    out = []
    for key,a,h,b,k in holdout:
        left = max(0,min(g*a+c for g,c in low))
        right = min(1,max(g*h+c for g,c in high))
        gap = max(0,left-k,b-right)
        out.append(dict(id=key,predicted_B=[float(left),float(right)] if left<=right else None,
                        observed_B=[float(b),float(k)],gap=float(gap),
                        status="excluded" if gap>0 else "overlap"))
    return dict(basis,status="compatible",gain=[float(g0),float(g1)],
                offset=[float(min(b for g,b in low)),float(max(b for g,b in high))],
                holdout=out,joint_holdout=joint_gap(lower,upper,g0,g1,holdout))


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
