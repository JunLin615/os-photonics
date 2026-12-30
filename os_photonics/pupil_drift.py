"""One calibrated multiplicative response coordinate across two instruments."""
from .pupil_budget import _span
from .sector_pupil import _interval, _number


def _coordinate(*,source,coordinate,main,guard,panels=1,shared=True):
    if (not isinstance(source,str) or not source.strip() or type(panels) is not int
            or panels<1 or type(shared) is not bool or (not shared and panels!=1)):
        raise ValueError("supply calibration provenance and positive subdivisions for shared drift")
    a,b = _interval(coordinate)
    slopes = {name:{k:_number(s) for k,s in values.items()}
              for name,values in (("main",main),("guard",guard))}
    if any(1+min(a*s,b*s)<=0 for row in slopes.values() for s in row.values()):
        raise ValueError("nonpositive drift multiplier")
    def multiplier(lo,hi):
        def apply(name,key):
            s = slopes[name][key]
            return 1+min(lo*s,hi*s),1+max(lo*s,hi*s)
        return apply
    edges = [a+(b-a)*i/panels for i in range(panels+1)]
    return shared,slopes,edges,multiplier


def envelope(run,drift,**kwargs):
    """Union all outer fits. Seek a joint witness only at a common drift."""
    shared,slopes,edges,multiplier = _coordinate(**drift)
    for name,role in (("main","spectrometer"),("guard","guard")):
        if set(slopes[name])!={row["id"] for row in kwargs[role]["frames"]}:
            raise ValueError("supply slopes for every frame in both instruments")
    panels = []
    fits = []
    trial = None
    for lo,hi in zip(edges,edges[1:]):
        result = run(**kwargs,gain=multiplier(lo,hi))
        panel = dict(coordinate=_span([lo,hi]),outer_status=result["status"],
                     vertices=len(result.get("fit_vertices",[])))
        panels.append(panel)
        if result["status"]=="fit_mismatch":
            continue
        if "fit_vertices" not in result:
            return dict(result,drift=drift)
        fits.append(result)
        if trial is not None or not result["joint_weights"]:
            continue
        mid = (lo+hi)/2
        inner = run(**kwargs,gain=multiplier(mid,mid)) if shared and lo!=hi else result
        panel["trial_status"] = inner["status"]
        if inner.get("joint_weights"):
            trial = dict(inner,trial_drift=str(mid) if shared else None)
    if not fits:
        return dict(result,drift=drift,drift_panels=panels)
    report = dict(trial or fits[0],drift=drift,drift_panels=panels)
    report.pop("vertices_per_box",None)
    report["fit_vertices"] = [list(row) for row in sorted({tuple(v) for fit in fits for v in fit["fit_vertices"]})]
    def hull(rows):
        rows = list(rows)
        return [min(a for a,b in rows),max(b for a,b in rows)]
    report["band_fractions"] = [hull(rows) for rows in zip(*(fit["band_fractions"] for fit in fits))]
    predictions = []
    for rows in zip(*(fit["holdout"] for fit in fits)):
        key = "ratio" if "ratio" in rows[0] else "share"
        predictions.append({"id":rows[0]["id"],key:hull(row[key] for row in rows)})
    report["holdout"] = predictions
    if trial is None:
        report.update(status="holdout_mismatch" if all(f["status"]=="holdout_mismatch" for f in fits)
                      else "unresolved",joint_weights=None,reason="no shared response witness")
    return report
