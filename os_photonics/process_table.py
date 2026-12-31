"""Standalone standard-library reader for process-box power responses."""
from hashlib import sha256
import json
from math import fsum, isfinite, prod, prod
from itertools import product
import sys


def _digest(data):
    return sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def pack(system, models, confirmed, status, source, kind):
    """Keep each joint optical box as one row across all conditions."""
    data = dict(format="process-power-1", id=system["id"], source=system["source"],
                training_source=source, training_kind=kind, confirmed=confirmed, transfer=status,
                domain=[], models=models)
    layers = [dict(device=d["id"],layer=i,limits_nm=span)
              for d in system["stacks"] for i,span in enumerate(d.get("layer_errors_nm",[]))]
    if layers:
        data["layers"] = layers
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
    return _score(table,rows,[])


def _paths(row,domain):
    """Compile serial paths on the same joint process box. None means uncovered."""
    if set(row)-{"id","paths","limits_W","uncovered_W"} or not row["paths"]:
        raise ValueError("supply named paths and receiver limits")
    for path in row["paths"]:
        if set(path)!={"power_W","steps"} or not path["steps"]:
            raise ValueError("give launch watts and a nonempty path")
        indices = []
        for j,step in enumerate(path["steps"]):
            if set(step)!={"channel","ray"} or step["channel"] not in domain:
                raise ValueError("use a known channel and a ray without power")
            offset,channel = domain[step["channel"]]
            if j+1<len(path["steps"]) and channel["quantity"] not in ("R","T"):
                raise ValueError("absorption must terminate a path")
            ray = step["ray"]
            wave = ray["wavelength_nm"]
            if (type(wave) not in (int,float) or not isfinite(wave) or wave<=0
                    or ray.get("polarization") not in ("s","p")
                    or type(ray.get("angle_deg")) not in (int,float) or not isfinite(ray["angle_deg"])
                    or "power_W" in ray or "weight" in ray):
                raise ValueError("require a single s or p ray at each step")
            if j==0:
                launch = wave,ray["polarization"]
            if (wave,ray["polarization"])!=launch:
                raise ValueError("use fixed wavelength and a transported s or p basis")
            indices.append(offset+channel["samples"].index(ray) if ray in channel["samples"] else None)
        yield tuple(indices),_power(path["power_W"])


def _score(table, rows, grades):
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
        if "paths" not in row and set(row)-{"id","device","quantity","layer_span","limits_W","samples","uncovered_W"}:
            raise ValueError("unexpected channel fields")
        if "paths" not in row:
            offset,channel = domain[row["id"]]
            if any(channel[k]!=row.get(k) for k in ("device","quantity","layer_span")):
                raise ValueError("incompatible channel")
        low,high = map(_power,row["limits_W"])
        if low>high:
            raise ValueError("reversed limits")
        covered,missing = [], [_power(row.get("uncovered_W",0))]
        unknown = []
        if "paths" in row:
            for i,(indices,watts) in enumerate(_paths(row,domain)):
                if None in indices:
                    missing.append(watts)
                    unknown.append(i)
                else:
                    covered.append((indices,watts))
        for i,sample in enumerate(row.get("samples",[])):
            ray = dict(sample)
            watts = _power(ray.pop("power_W"))
            if any(type(ray.get(k)) not in (int,float) or not isfinite(ray[k])
                   for k in ("wavelength_nm","angle_deg")) or ray["wavelength_nm"]<=0:
                raise ValueError("give finite angle and positive wavelength")
            if ray in channel["samples"]:
                covered.append(((offset+channel["samples"].index(ray),),watts))
            else:
                missing.append(watts)
                unknown.append(i)
        total = fsum(w for _,w in covered)
        absent = fsum(missing)
        _power(total+absent)
        channels.append(dict(id=row["id"],covered_W=total,uncovered_W=absent,
                             unmatched_indices=unknown,limits_W=[low,high],predicted_W=None))
        weights.append(covered)

    for model in data["models"]:
        for ranges in model["ranges"]:
            if len(ranges)!=start:
                raise ValueError("incomplete box")
            inside = possible = True
            for c,terms in zip(channels,weights):
                lo = fsum(w*prod(ranges[i][0] for i in path) for path,w in terms)
                hi = fsum(w*prod(ranges[i][1] for i in path) for path,w in terms)+c["uncovered_W"]
                a,b = c["predicted_W"] or (lo,hi)
                c["predicted_W"] = [min(a,lo),max(b,hi)]
                left,right = c["limits_W"]
                inside &= left<=lo and hi<=right
                possible &= lo<=right and hi>=left
            grades.append("pass" if inside else "unresolved" if possible else "fail")
    decision = grades[0] if data["confirmed"] and grades and len(set(grades))==1 else "unresolved"
    return dict(id=data["id"],channels=channels,decision=decision,transfer=data["transfer"],
                acceptance=decision if data["transfer"]=="feasible" else "unresolved")



def plan(*, table, rows, options):
    """Search priced layer controls without fitting or solving optical fields."""
    grades = []
    baseline = _score(table,rows,grades)
    data = table["data"]
    layers = {(r["device"],r["layer"]):(i,r["limits_nm"]) for i,r in enumerate(data.get("layers",[]))}
    if not layers or not options:
        raise ValueError("export independent layer errors and supply control options")
    boxes = [b for m in data["models"] for b in m["layer_boxes_nm"]]
    if len(boxes)!=len(grades):
        raise ValueError("missing layer boxes")
    groups, ids = {}, set()
    for option in options:
        key = option["device"],option["layer"]
        name, cost = option["id"], option["cost"]
        if (set(option)!={"id","device","layer","cost","limits_nm"} or
                not isinstance(name,str) or not name.strip() or name in ids or
                type(cost) is not int or cost<=0 or type(key[1]) is not int or key not in layers):
            raise ValueError("name unique actions with positive integer costs on independent layers")
        ids.add(name)
        i,(lo,hi) = layers[key]
        a,b = option["limits_nm"]
        if (any(type(x) not in (int,float) or not isfinite(x) for x in (a,b))
                or not lo<=a<=b<=hi):
            raise ValueError("control must be inside original thickness error interval")
        # Closed faces are included in the adjacent retained box. Keep all
        # incident cells for a point constraint, which has no interior.
        def intersects(box):
            l,h = box[i]
            return l<=a<=h if a==b else l<b and h>a
        mask = sum(1<<j for j,box in enumerate(boxes) if intersects(box))
        groups.setdefault(key,[(None,0,-1)]).append((name,cost,mask))
    if prod(map(len,groups.values()))>65536:
        raise ValueError("reduce the number of control combinations")
    passing = sum(1<<i for i,g in enumerate(grades) if g=="pass")
    failing = sum(1<<i for i,g in enumerate(grades) if g=="fail")
    counts = dict.fromkeys(("pass","fail","unresolved"),0)
    best = uncertain = None
    best_mask = 0
    for items in product(*groups.values()):
        mask = (1<<len(boxes))-1
        for _,_,bits in items:
            mask &= bits
        decision = "unresolved"
        if data["confirmed"] and mask:
            if not mask & ~passing:
                decision = "pass"
            elif not mask & ~failing:
                decision = "fail"
        counts[decision] += 1
        cost = sum(item[1] for item in items)
        candidate = dict(cost=cost,selected=[name for name,_,_ in items if name is not None],
                         boxes=mask.bit_count() if hasattr(int,"bit_count") else bin(mask).count("1"))
        if decision=="pass" and (best is None or cost<best["cost"]):
            best = candidate
            best_mask = mask
        if decision=="unresolved" and (uncertain is None or cost<uncertain["cost"]):
            uncertain = candidate
    prediction = None
    if best is not None:
        narrowed = []
        bits = iter(range(len(boxes)))
        for m in data["models"]:
            ranges = [r for r in m["ranges"] if (1<<next(bits)) & best_mask]
            narrowed.append(dict(m,ranges=ranges))
        subset = dict(data,models=narrowed)
        prediction = read(table=dict(data=subset,sha256=_digest(subset)),rows=rows)
    return dict(baseline=baseline,counts=counts,blind_pass=best,lowest_unresolved=uncertain,
                prediction=prediction,
                accepted=best if data["transfer"]=="feasible" else None)


if __name__=="__main__":
    request = json.load(sys.stdin)
    run = plan if "options" in request else read
    json.dump(run(**request),sys.stdout,allow_nan=False)
