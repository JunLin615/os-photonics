"""Joint count and film predictions over one shared unknown source center."""
import json
import sys

from .pupil_budget import _span
from .pupil_joint import solve as _solve
from .sector_pupil import _interval


def solve(*,spectrometer,center_panels=1,**kwargs):
    """Keep every fit-feasible center panel in the held and optical predictions."""
    if type(center_panels) is not int or center_panels<1:
        raise ValueError("positive center subdivisions required")
    lo,hi = _interval(spectrometer["source_interval_nm"])
    edges = [lo+(hi-lo)*i/center_panels for i in range(center_panels+1)]
    reports = []
    fits = []
    for a,b in zip(edges,edges[1:]):
        interval = _span([a,b])
        result = _solve(spectrometer=dict(spectrometer,source_interval_nm=interval),**kwargs)
        audit = result.get("spectrum",{})
        summary = dict(center_nm=interval,status=result["status"],fit_vertices=len(audit.get("fit_vertices",[])))
        reports.append(summary)
        if result["status"]=="fit_mismatch":
            continue
        if "residual_W" not in result:
            return dict(status=result["status"],panels=reports,reason="incomplete optical fit",detail=result)
        summary.update(residual_W=result["residual_W"],trial_center_nm=audit.get("trial_center_nm"),
                       count_status=audit["status"],joint_weights=audit["joint_weights"])
        if "drift_panels" in audit:
            summary.update(drift_panels=audit["drift_panels"],trial_drift=audit.get("trial_drift"))
        fits.append((summary,audit["holdout"]))
    if not fits:
        return dict(status="fit_mismatch",panels=reports)
    predictions = []
    for rows in zip(*(hold for _,hold in fits)):
        key = "ratio" if "ratio" in rows[0] else "share"
        predictions.append({"id":rows[0]["id"],key:[min(r[key][0] for r in rows),max(r[key][1] for r in rows)]})
    lower = min(s["residual_W"][0] for s,_ in fits)
    upper = max(s["residual_W"][1] for s,_ in fits)
    states = {s["count_status"] for s,_ in fits}
    status = "above" if lower>0 else "below" if upper<0 else "unresolved"
    if "not_excluded" not in states:
        status = "unresolved" if "unresolved" in states else "holdout_mismatch"
    return dict(status=status,panels=reports,residual_W=[lower,upper],holdout=predictions,
                fit_intervals_nm=[s["center_nm"] for s,_ in fits])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
