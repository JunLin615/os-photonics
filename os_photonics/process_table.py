"""Standalone standard-library reader for process-box power responses."""
from hashlib import sha256
import json
from math import fsum, isfinite
import sys


def _digest(data):
    return sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def pack(system, models, confirmed, status, source, kind):
    """Keep each joint optical box as one row across all conditions."""
    data = dict(format="process-power-1", id=system["id"], source=system["source"],
                training_source=source, training_kind=kind, confirmed=confirmed, transfer=status,
                domain=[], models=models)
    for row in system["rows"]:
        samples = [{k:v for k,v in ray.items() if k!="power_W"} for ray in row["samples"]]
        data["domain"].append(dict(id=row["id"],device=row["device"],quantity=row["quantity"],
                                   layer_span=row.get("layer_span"),samples=samples))
    return dict(data=data,sha256=_digest(data))


def _power(x):
    if type(x) not in (float,int) or not isfinite(x) or x<0:
        raise ValueError("expected nonnegative finite watts")
    return x


def read(*, table, rows):
    """Integrate new incoherent powers at exact stored conditions only."""
    data = table["data"]
    if data["format"]!="process-power-1" or _digest(data)!=table["sha256"]:
        raise ValueError("unrecognized or changed process table")
    domain = {}
    start = 0
    for channel in data["domain"]:
        domain[channel["id"]] = start,channel
        start += len(channel["samples"])
    if not rows or len({r["id"] for r in rows})!=len(rows):
        raise ValueError("give distinct channel ids")
    channels, weights = [], []
    for row in rows:
        if set(row)-{"id","device","quantity","layer_span","limits_W","samples","uncovered_W"}:
            raise ValueError("unexpected channel fields")
        offset,channel = domain[row["id"]]
        if any(channel[k]!=row.get(k) for k in ("device","quantity","layer_span")):
            raise ValueError("incompatible channel")
        low,high = map(_power,row["limits_W"])
        if low>high:
            raise ValueError("reversed limits")
        covered,missing = [], [_power(row.get("uncovered_W",0))]
        unknown = []
        for i,sample in enumerate(row["samples"]):
            ray = dict(sample)
            watts = _power(ray.pop("power_W"))
            if any(type(ray.get(k)) not in (int,float) or not isfinite(ray[k])
                   for k in ("wavelength_nm","angle_deg")) or ray["wavelength_nm"]<=0:
                raise ValueError("give finite angle and positive wavelength")
            if ray in channel["samples"]:
                covered.append((offset+channel["samples"].index(ray),watts))
            else:
                missing.append(watts)
                unknown.append(i)
        total = fsum(w for _,w in covered)
        absent = fsum(missing)
        _power(total+absent)
        channels.append(dict(id=row["id"],covered_W=total,uncovered_W=absent,
                             unmatched_indices=unknown,limits_W=[low,high],predicted_W=None))
        weights.append(covered)

    grades = set()
    for model in data["models"]:
        for ranges in model["ranges"]:
            if len(ranges)!=start:
                raise ValueError("incomplete box")
            inside = possible = True
            for c,terms in zip(channels,weights):
                lo = fsum(w*ranges[i][0] for i,w in terms)
                hi = fsum(w*ranges[i][1] for i,w in terms)+c["uncovered_W"]
                a,b = c["predicted_W"] or (lo,hi)
                c["predicted_W"] = [min(a,lo),max(b,hi)]
                left,right = c["limits_W"]
                inside &= left<=lo and hi<=right
                possible &= lo<=right and hi>=left
            grades.add("pass" if inside else "unresolved" if possible else "fail")
    decision = grades.pop() if data["confirmed"] and len(grades)==1 else "unresolved"
    return dict(id=data["id"],channels=channels,decision=decision,transfer=data["transfer"],
                acceptance=decision if data["transfer"]=="feasible" else "unresolved")


if __name__=="__main__":
    json.dump(read(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
