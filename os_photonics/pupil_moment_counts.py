"""Independent two-port spectral moments applied to a continuous power bound."""
from fractions import Fraction as F
from math import log
import json
import sys

from .analyzer_swap import _Dark
from .count_limits import _conditional, _mean_interval
from .pupil_budget import _span
from .sector_pupil import _interval, _number


def _value(x):
    return F(x) if isinstance(x,str) else _number(x)


def _share(p,gain):
    return p/(p+(1-p)*gain)


def _net_share(row,off,alpha):
    # Conditional binomial share of the two total Poisson counts.
    # Use a separate interval for the total mean. The raw share
    # includes background and needs the blocked means subtracted.
    t,c = row["T"],row["C"]
    if not t+c:
        return F(0),F(1)
    raw = _conditional(t,c,log(4/alpha))
    mean = _mean_interval(t+c,log(8/alpha))
    if F(mean[0])<=sum(interval[1] for interval in off.values()):
        return F(0),F(1)
    values = [(F(p)*F(m)-a)/(F(m)-a-b)
              for p in raw for m in mean for a in off["T"] for b in off["C"]]
    return min(values),max(values)


def _drift(rows, m, total, times, rate):
    """Project the two zero orders and gain Lipschitz constraints onto every frame."""
    distance = [[rate*abs(t-u) for u in times] for t in times]
    lows = [max(row[2]-d for row, d in zip(rows, ds)) for ds in distance]
    highs = [min(row[3]+d for row, d in zip(rows, ds)) for ds in distance]
    if any(a > b for a, b in zip(lows, highs)):
        return None
    bounds = []
    for lower, upper, ds in zip(lows, highs, distance):
        def moment_sum(gain, index):
            # Use the greatest allowed gains for the smallest moment sum.
            def extreme(i):
                return max(lows[i], gain-ds[i]) if index else min(highs[i], gain+ds[i])
            return sum(2*_share(rows[i][index], extreme(i))-1 for i in (0, m))

        if moment_sum(upper, 0) > total or moment_sum(lower, 1) < total:
            return None
        lo, hi = lower, upper
        for _ in range(48):
            mid = (lo+hi)/2
            if moment_sum(mid, 0) > total:
                lo = mid
            else:
                hi = mid
        left = lo
        lo, hi = lower, upper
        for _ in range(48):
            mid = (lo+hi)/2
            if moment_sum(mid, 1) < total:
                hi = mid
            else:
                lo = mid
        bounds.append((left, hi))
        if not rate:
            return bounds*len(rows)
    return bounds


def solve(*,source,kind,risk,frames,independent_response,balanced_kernel,stationary,
          stable_dark,simultaneous,independent_poisson,unsaturated,model,conditional=False,
          common_gain=False, outward=False, times_s=None, gain_rate_per_s=None):
    """Inputs are normalized by the known incident power including the fixed tail."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(risk)<1 or not 2<=len(frames)<=10 or len(frames)%2):
        raise ValueError("require source, kind, family risk and two equal sets of moments")
    if type(conditional) is not bool:
        raise ValueError("conditional must be boolean")
    result = dict(conditional=conditional,source=source,kind=kind,risk=risk,status="unresolved",counts={})
    if not all(x is True for x in (independent_response,balanced_kernel,stationary,stable_dark,
                                    simultaneous,independent_poisson,unsaturated)):
        return dict(result,reason="confirm acquisition and independent calibrated spectral kernels")
    if type(common_gain) is not bool or type(outward) is not bool or (outward and conditional):
        raise ValueError("use boolean options and unconditional counts for outward bounds")
    raw_risk = _number(risk)/(4*len(frames)) if outward else None
    if outward:
        result["outward"] = True
    nominal = _interval(model["nominal_W"])
    residual = _number(model["residual_W"])
    y = list(map(_value,model["multipliers_W"]))
    ref = list(map(_value,model["moments"]))
    m = len(frames)//2
    if (len(y)!=len(frames) or len(ref)!=len(y) or residual<0 or
            not 0<ref[0]+ref[m]<=1 or min(ref[0],ref[m])<0 or
            any(abs(v)>ref[i//m*m] for i,v in enumerate(ref)) or
            not isinstance(model["source"],str) or not model["source"].strip()):
        raise ValueError("provide the matched reference moments, dual coefficients and power bound")
    result["model"] = model
    rows = []
    seen = set()
    for i,row in enumerate(frames):
        key = row["id"]
        alpha = risk/len(frames)
        dark = _Dark(row["dark"],1,alpha/4 if conditional else alpha, raw_risk=raw_risk)
        g,h = _interval(row["gain"])
        if (set(row)!={"id","T","C","dark","gain","state","order"}
                or not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen
                or g<=0 or type(row["state"]) is not int or type(row["order"]) is not int
                or (row["state"],row["order"])!=divmod(i,m)):
            raise ValueError("order rows by state then order, with unique IDs and positive gains")
        seen.update((key,dark.key))
        net = dark.add(row)
        result["counts"][key] = dark.describe()
        if net is None:
            return dict(result,status="count_mismatch")
        p,q = dark.probability(net)
        if conditional:
            l,h2 = _net_share(row,dark.off,alpha)
            p,q = max(p,l),min(q,h2)
            if p>q:
                return dict(result,status="count_mismatch")
        rows.append((p,q,g,h))
    if times_s is not None or gain_rate_per_s is not None or common_gain:
        if common_gain:
            if times_s is not None or gain_rate_per_s is not None:
                raise ValueError("choose either common gain or a time model")
            times, rate = [F(0)]*len(rows), F(0)
        else:
            if not isinstance(times_s, dict) or set(times_s) != {f["id"] for f in frames}:
                raise ValueError("supply a time for each bright frame ID")
            times = [_number(times_s[f["id"]]) for f in frames]
            rate = _number(gain_rate_per_s)
            if rate < 0:
                raise ValueError("gain slope must be nonnegative")
        gains = _drift(rows, m, ref[0]+ref[m], times, rate)
        if gains is None:
            return dict(result, status="gain_mismatch")
        if common_gain:
            result["common_gain"] = _span(gains[0])
        else:
            result["gain_bounds"] = {f["id"]: _span(g) for f, g in zip(frames, gains)}
        rows = [(row[0], row[1], *gain) for row, gain in zip(rows, gains)]
    intervals = [(2*_share(p,h)-1,2*_share(q,g)-1) for p,q,g,h in rows]
    result["observed"] = [_span(row) for row in intervals]
    # Fixed core total leaves one variable for the two zero-order powers.
    total = ref[0]+ref[m]
    l = max(F(0),intervals[0][0],total-intervals[m][1])
    h = min(total,intervals[0][1],total-intervals[m][0])
    for i,(a,b) in enumerate(intervals):
        need = max(a,-b)
        if i<m:
            l = max(l,need)
        else:
            h = min(h,total-need)
    if l>h:
        return dict(result,status="moment_mismatch")
    # Other moments lie between ± the corresponding state power.
    # The objective is piecewise linear with breakpoints when a
    # measured endpoint crosses that cap.
    points = {l,h}
    for i,(a,b) in enumerate(intervals):
        for value in (-a,b):
            x = value if i<m else total-value
            if l<x<h:
                points.add(x)
    def project(x,select):
        power = [x,total-x]
        objective = sum((power[j]-ref[j*m])*y[j*m] for j in (0,1))
        for i,(a,b) in enumerate(intervals):
            if i%m:
                r = power[i//m]
                objective += select((v-ref[i])*y[i] for v in (max(-r,a),min(r,b)))
        return objective
    lo = nominal[0]-residual+min(project(x,min) for x in points)
    hi = nominal[1]+residual+max(project(x,max) for x in points)
    return dict(result,status="outer_only",state0=_span([l,h]),power_W=_span([lo,hi]))


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
