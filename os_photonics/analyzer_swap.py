"""Conditional two-port polarimetry with a common gain and varying flux."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_state import _axis, _nearest, _prediction
from .count_limits import _conditional
from .pupil_budget import _span
from .pupil_analyzer import _project, _evaluate
from .sector_pupil import _interval, _number


def _share(p, gain):
    return p/(p+(1-p)*gain)


def _solver(rows, lo, hi):
    cuts = []
    for axis, (a,b) in rows:
        cuts.append((axis, 2*_share(b, lo)-1))
        cuts.append((tuple(-x for x in axis), 1-2*_share(a, hi)))

    def solve(extra=()):
        point = _nearest(cuts+list(extra))
        if point is not None:
            return dict(stokes_quv=list(map(float, point)))
    return solve


def _gain(rows, indices, prior):
    # Opposite ideal axes make the underlying signal odds reciprocal.
    # Every endpoint is nonnegative, with p=0 or 1 handled separately.
    (x, a), (y, b) = (rows[i] for i in indices)
    if any(u+v for u,v in zip(x,y)):
        raise ValueError("swap settings must have opposite calibrated axes")
    limits = list(prior)
    for i in (0, 1):
        if a[i] in (0,1) or b[i] in (0,1):
            continue
        square = a[i]*b[i]/((1-a[i])*(1-b[i]))
        if not prior[0]**2 <= square <= prior[1]**2:
            if (i == 0 and square > prior[1]**2) or (i == 1 and square < prior[0]**2):
                return None
            continue
        low, high = prior
        for _ in range(48):
            mid = (low+high)/2
            if mid*mid <= square:
                low = mid
            else:
                high = mid
        limits[i] = (low, high)[i]
    return limits if limits[0] <= limits[1] else None


def compare(*, source, kind, frames, swap, gain_ratio, alpha, independent_dark_free,
            simultaneous, unsaturated, common_response, panels=4, tangents=4):
    """Enclose fit projections and check held rows at one unknown T/C gain."""
    if not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured"):
        raise ValueError("declare acquisition provenance and kind")
    report = dict(source=source, kind=kind, alpha=alpha, gain_ratio=gain_ratio, swap=swap)
    if any(flag is not True for flag in (independent_dark_free, simultaneous, unsaturated, common_response)):
        return dict(report, status="unresolved", reason="dark, timing, clipping or gain assumption")
    prior = _interval(gain_ratio)
    if (prior[0] <= 0 or not 1e-12 <= _number(alpha) < 1 or
            not isinstance(frames,list) or not 3 <= len(frames) <= 12 or
            any(type(n) is not int or n <= 0 for n in (panels,tangents))):
        raise ValueError("expected positive gain, fixed risk, 3–12 frames and positive subdivisions")
    fit, held, names = [], [], {}
    threshold = math.log(2*len(frames)/alpha)
    intervals = {}
    for row in frames:
        key = row["id"]
        if (not isinstance(key,str) or not key.strip() or key in intervals or
                set(row) != {"id","split","analyzer_quv","T","C"} or
                row["split"] not in ("fit","holdout") or
                any(type(n) is not int or not 0 <= n <= 10**12 for n in (row["T"],row["C"]))):
            raise ValueError("provide distinct IDs, split, axis and two raw integers")
        p = tuple(map(F, _conditional(row["T"], row["C"], threshold)))
        intervals[key] = _span(p)
        record = _axis(row["analyzer_quv"]), p
        if row["split"] == "fit":
            names[key] = len(fit)
            fit.append(record)
        else:
            held.append((key, record))
    if (not held or not isinstance(swap,(list,tuple)) or len(swap) != 2 or
            swap[0] == swap[1] or any(name not in names for name in swap)):
        raise ValueError("use two distinct fit IDs for the swap and reserve a holdout")
    report.update(probabilities=intervals, panels=panels, tangents=tangents)
    gain = _gain(fit, [names[name] for name in swap], prior)
    if gain is None:
        return dict(report, status="fit_mismatch")
    report["calibrated_ratio"] = _span(gain)
    edges = [gain[0]+(gain[1]-gain[0])*i/panels for i in range(panels+1)]
    feasible, witness = [], None
    joint = fit+[row for _,row in held]
    compatible = False
    for lo,hi in zip(edges,edges[1:]):
        solve = _solver(fit,lo,hi)
        point = solve()
        if point is None:
            continue
        feasible.append((solve, point))
        if _solver(joint,lo,hi)() is not None:
            compatible = True
            if witness is None:
                g = (lo+hi)/2
                state = _solver(joint,g,g)()
                if state is not None:
                    witness = dict(state, gain=float(g))
    if not feasible:
        return dict(report, status="fit_mismatch")

    def projection(axis):
        bounds = [_prediction(solve,axis,point)["share"] for solve,point in feasible]
        return [min(low for low,_ in bounds),max(high for _,high in bounds)]

    axes = [row["analyzer_quv"] for row in frames if row["split"] == "fit"]
    projected = _project(axes, tangents, projection)
    status = "not_excluded" if witness else "unresolved" if compatible else "holdout_mismatch"
    predictions = [dict(id=key,share=projection(axis)) for key,(axis,_) in held]
    return dict(report, status=status, joint_witness=witness, fit_panels=len(feasible),
                holdout=predictions, **projected)


def solve(*, alpha, analyzer, observation, **options):
    """Use one fixed family across the target analyzer and the pilot."""
    if "alpha" in observation or "alpha" in analyzer or not 2e-12 <= _number(alpha) < 1:
        raise ValueError("use one family risk in [2e-12,1)")
    result = compare(**analyzer,alpha=alpha/2)
    state = dict(audit={k:v for k,v in result.items() if k not in ("Q","U","projections")})
    if "projections" in result:
        state.update({k:result[k] for k in ("Q","U","projections")})
    return dict(_evaluate(state=state,observation=dict(observation,alpha=alpha/2),**options),alpha=alpha)


if __name__ == "__main__":
    request = json.load(sys.stdin)
    print(json.dumps((solve if "observation" in request else compare)(**request),allow_nan=False))
