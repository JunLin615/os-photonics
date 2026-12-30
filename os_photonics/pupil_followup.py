"""One prospective count pair chosen without a nominal source distribution."""
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_decision import _predict, _prepare
from .sector_pupil import _interval, _number


def plan(*, result, candidates, risk, goal="both"):
    """Choose one setting using projected intervals, with no nominal weights."""
    if goal not in ("both","above","below"):
        raise ValueError("choose both, above or below before any follow-up counts")
    if (result.get("status")!="unresolved" or result.get("spectrum",{}).get("status")!="not_excluded"
            or "vertex_residual_W" not in result):
        return dict(status="unresolved",reason="require an unresolved compatible optical interval")
    total = _number(result["alpha"])+_number(risk)
    if _number(risk)<_number(1e-12) or total>=1:
        raise ValueError("reserve a separate risk for one fresh pair")
    negative,positive = (_prepare(result,side) for side in ("nonpositive","nonnegative"))
    if not candidates or len({row["id"] for row in candidates})!=len(candidates):
        raise ValueError("identify each proposed command once")
    trials = []
    for row in candidates:
        if set(row)!={"id","T","C"} or not isinstance(row["id"],str) or not row["id"].strip():
            raise ValueError("give setting ID and two response arrays")
        left = _predict(negative,row["T"],row["C"])
        right = _predict(positive,row["T"],row["C"])
        shifts = [_number(b)-_number(a) for a,b in zip(left,right)]
        a,b = shifts
        score = {"both":max(min(a,b),-max(a,b)),"above":max(-a,b),"below":max(a,-b)}[goal]
        trials.append(dict(id=row["id"],nonpositive=left,nonnegative=right,score=_span([score])[0]))
    best = max(trials,key=lambda x:x["score"])
    return dict(status="planned" if best["score"]>0 else "unresolved",risk=risk,goal=goal,
                initial_risk=result["alpha"],combined_risk=_span([total])[1],
                selected=best if best["score"]>0 else None,trials=trials)


def decide(*, design, setting, exposure, same_distribution, independent_poisson,
           simultaneous, unsaturated, stable_dark, calibration_valid, fresh):
    """Test one independent blocked and science pair at the selected setting."""
    if design["status"]!="planned":
        return dict(status="unresolved",reason="no planned command")
    command = design["selected"]
    if setting!=command["id"]:
        raise ValueError("wrong follow-up setting")
    if not all(flag is True for flag in (same_distribution,independent_poisson,simultaneous,
                                         unsaturated,stable_dark,calibration_valid,fresh)):
        return dict(status="unresolved",reason="unconfirmed acquisition or calibration")
    if (set(exposure)!={"id","T","C","dark"} or not isinstance(exposure["id"],str)
            or not exposure["id"].strip()):
        raise ValueError("use one raw science and blocked pair")
    dark = _Dark(exposure["dark"],1,design["risk"])
    net = dark.add(exposure)
    report = dict(setting=setting,counts=dark.describe(),combined_risk=design["combined_risk"])
    if net is None:
        return dict(report,status="incompatible",reason="background")
    a,b = dark.probability(net)
    def excluded(key):
        lo,hi = _interval(command[key])
        return b<lo or a>hi
    above,below = excluded("nonpositive"),excluded("nonnegative")
    status = "incompatible" if above and below else "above" if above else "below" if below else "unresolved"
    return dict(report,status=status,share=_span([a,b]))


if __name__=="__main__":
    request = json.load(sys.stdin)
    run = decide if "design" in request else plan
    print(json.dumps(run(**request),allow_nan=False))
