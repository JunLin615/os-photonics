"""Choose one complementary linear analyzer to distinguish two fixed model families."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_state import _axis
from .pupil_budget import _span
from .pupil_roll import _sweep
from .sector_pupil import _interval, _number


def _range(*, axis, core_count, q_u, roll_deg, visibility, extra_T, extra_C):
    """Enclose the observed T probability conditional on the raw pair total."""
    scale = _number(core_count)
    q,u,_ = _axis([*q_u,0])
    x,y,_ = _axis([*axis,0])
    contrast = _interval(visibility)
    a,b = _interval(extra_T)
    c,d = _interval(extra_C)
    if scale<=0 or min(a,c)<0 or contrast[0]<0 or contrast[1]>1:
        raise ValueError("require positive core, nonnegative extra counts and physical visibility")
    if not roll_deg or any(not -90<=lo<=hi<=90 for lo,hi in map(_interval,roll_deg)):
        raise ValueError("use absolute roll arcs in [-90,90] degrees")
    # Rotate each instrument axis toward lab +U by twice the physical roll.
    # A balanced splitter makes core T+C independent of the angle.
    projections = [_number(v)*r for v in _sweep(x,y,q,u,roll_deg) for r in contrast]
    low = max(F(0),(1+min(projections))/2-F("1e-11"))
    high = min(F(1),(1+max(projections))/2+F("1e-11"))
    return _span([(scale*low+a)/(scale+a+d),(scale*high+b)/(scale+b+c)])


def design(*, settings, axes, risk):
    """Maximize worst-case raw share gap on a supplied finite command set."""
    if (not settings or not axes or not 1e-12<=_number(risk)<1
            or len(set(row["id"] for row in settings))!=len(settings)):
        raise ValueError("require distinct settings, candidate axes and risk in [1e−12,1)")
    rows = []
    for setting in settings:
        key = setting["id"]
        if not isinstance(key,str) or not key.strip():
            raise ValueError("identify each setting")
        for axis in axes:
            first,second = [_range(axis=axis,**case) for case in setting["hypotheses"]]
            left,right = (0,1) if first[0]<=second[0] else (1,0)
            bands = [first,second]
            a,b = _number(bands[left][1]),_number(bands[right][0])
            gap = max(F(0),b-a)
            trial = dict(id=key,axis=axis,bands=bands,gap=_span([gap])[0])
            if gap:
                # A one-sided Hoeffding tail pays the entire risk for
                # either true class. Keep the threshold rational at replay.
                trial.update(low_index=left,threshold=str((a+b)/2),
                             minimum_total=math.ceil(2*F(math.log(1/risk)+1e-12)/(gap*gap)))
            rows.append(trial)
    best = max(rows,key=lambda t:t["gap"])
    return dict(status="separated" if best["gap"] else "unresolved",risk=risk,trials=rows,
                selected=best if best["gap"] else None)


def classify(*, settings, axes, risk, setting_id, axis, T, C):
    """Apply the fixed design to one fresh pair of independent raw Poisson counts."""
    if any(type(x) is not int or not 0<=x<=10**12 for x in (T,C)):
        raise ValueError("require raw nonnegative integer counts")
    report = design(settings=settings,axes=axes,risk=risk)
    best = report["selected"]
    if not best:
        return report
    if setting_id!=best["id"] or axis!=best["axis"]:
        raise ValueError("pair does not match the selected command")
    total = T+C
    if total<best["minimum_total"]:
        return dict(report,status="unresolved",reason="insufficient total")
    index = best["low_index"]
    if F(T,total)>F(best["threshold"]):
        index = 1-index
    return dict(report,status="classified",index=index)


if __name__=="__main__":
    request = json.load(sys.stdin)
    run = classify if "T" in request or "C" in request else design
    print(json.dumps(run(**request),allow_nan=False))
