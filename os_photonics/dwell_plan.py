"""Compare calibrated endpoint readings by remaining uncertainty in one use case."""
import json
from math import isfinite
import sys

from . import solve


def _extent(items):
    return [min(a for a,b in items),max(b for a,b in items)]


def _worst(items):
    # The set of compatible panels changes at reading-interval endpoints.
    # A maximal family contains its largest lower endpoint.
    best = None
    for left,*_ in items:
        active = [row for row in items if row[0]<=left<=row[1]]
        lo = min(active,key=lambda row:row[2])
        hi = max(active,key=lambda row:row[3])
        if best is None or hi[3]-lo[2]>best["width"]:
            best = dict(width=hi[3]-lo[2],reading=left,range=[lo[2],hi[3]],endpoints_nm=[lo[4],hi[4]])
    return best


def plan(*,model,target,candidates,limit,run=solve):
    """One future scalar reading. Recompute the panel cover from its full input."""
    if (model.get("task")!="dwellcover" or not 1<=len(candidates)<=32
            or not isfinite(limit) or limit<0):
        raise ValueError("expected dwellcover, candidate list and nonnegative target width")
    report = run(dict(model,export_panels=True))["result"]
    ids = [o["id"] for o in report["probes"]]
    index = ids.index(target)
    panels = report["endpoint_panels"]
    if not panels:
        return dict(status="excluded")
    if len(panels)**2*len(candidates)>4e6:
        raise ValueError("reduce endpoint panels or candidate count")
    seen = set()
    scores = []
    for row in candidates:
        name,error = row["id"],row["abs_error"]
        if (name in seen or name==target or not isfinite(error) or not 0<=error<=1 or
                not isinstance(row.get("source"),str) or not row["source"].strip()):
            raise ValueError("use distinct calibrated probes separate from the target")
        seen.add(name)
        i = ids.index(name)
        items = []
        for cell in panels:
            l,h = cell["bounds"][i]
            items.append((l-error-1e-10,h+error+1e-10,*cell["bounds"][index],cell["range_nm"]))
        upper = _worst(items)
        # Only use a common reading with slack for the two point predictions.
        points = []
        for v in report["trials"]:
            if v["status"]!="witness" or error<1e-10:
                continue
            x,y = [v["probes"][j]["value"] for j in (i,index)]
            slack = error-1e-10
            points.append((x-slack,x+slack,y,y,v["endpoint_nm"]))
        lower = _worst(points)
        gap = max(0.,lower["width"]-2e-10) if lower else 0.
        if gap>upper["width"]+1e-9:
            raise ValueError("witness outside optical bound")
        status = "sufficient" if upper["width"]<=limit else "insufficient" if gap>limit else "unresolved"
        score = dict(id=name,status=status,width=[gap,upper["width"]],outer=upper,witness=lower)
        if "reading" in row:
            y = row["reading"]
            if not isfinite(y):
                raise ValueError("require finite calibrated readings")
            retained = [(a,b) for l,h,a,b,_ in items if l<=y<=h]
            score["conditional_range"] = _extent(retained) if retained else None
        scores.append(score)
    return dict(status="compared",target=target,limit=limit,prior=report["probes"][index]["range"],
                scores=scores)


if __name__=="__main__":
    print(json.dumps(plan(**json.load(sys.stdin)),allow_nan=False))
