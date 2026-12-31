"""Standalone standard-library reader for process-box power responses."""
from hashlib import sha256
import json
from math import fsum, isfinite, prod, cos, sin, radians, sqrt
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
    """Compile routes on a common process box, retaining missing branches."""
    current = "limits_A" in row
    if set(row)-{"id","paths","limits_A" if current else "limits_W",
                 "uncovered_A" if current else "uncovered_W"} or not row["paths"]:
        raise ValueError("supply named paths and matching receiver limits")
    for path in row["paths"]:
        fields = {"power_W","steps"}
        if current:
            fields.update(("responsivity_A_W","port"))
        if set(path)!=fields or not path["steps"]:
            raise ValueError("give launch watts, steps and detector settings for currents")
        weight = _power(path["power_W"])
        if current:
            if path["port"] not in ("+","-"):
                raise ValueError("use + or - detector terminal")
            weight = _power(weight*_power(path["responsivity_A_W"]))
            if path["port"]=="-":
                weight = -weight
        route = []
        active = {0}
        for j,step in enumerate(path["steps"]):
            if (set(step)-{"channel","ray","turn_deg"} or step["channel"] not in domain):
                raise ValueError("use a known channel and a ray without power")
            offset,channel = domain[step["channel"]]
            if j+1<len(path["steps"]) and channel["quantity"] not in ("R","T"):
                raise ValueError("absorption must terminate a path")
            ray = step["ray"]
            wave = ray["wavelength_nm"]
            turn = step.get("turn_deg",0)
            if (type(wave) not in (int,float) or not isfinite(wave) or wave<=0
                    or ray.get("polarization") not in ("s","p")
                    or type(ray.get("angle_deg")) not in (int,float) or not isfinite(ray["angle_deg"])
                    or type(turn) not in (float,int) or not isfinite(turn)
                    or "power_W" in ray or "weight" in ray):
                raise ValueError("require a single s or p launch label and finite basis turn")
            if j==0:
                launch = wave,ray["polarization"]
            if (wave,ray["polarization"])!=launch:
                raise ValueError("keep wavelength and launch label, use turn_deg to change basis")
            angle = turn % 180
            if angle==90:
                active = {1-i for i in active}
            elif angle:
                active = {0,1}
            indices = [None,None]
            for i in active:
                target = dict(ray,polarization=launch[1] if not i else ("p" if launch[1]=="s" else "s"))
                if target not in channel["samples"]:
                    route = None
                elif route is not None:
                    indices[i] = offset+channel["samples"].index(target)
            if route is not None:
                route.append((angle,indices))
        yield route,weight


def _bounds(route,ranges):
    """Unknown phase bounds from |Re(E1 E2*)| <= sqrt(P1 P2)."""
    if route is None:
        return 0,1
    a,b = (1,1),(0,0)
    total = (1,1)
    for angle,indices in route:
        if angle==90:
            a,b = b,a
        elif angle:
            c,s = abs(cos(radians(angle))),sin(radians(angle))
            def rotate(x,y):
                lo = max(0,c*sqrt(x[0])-s*sqrt(y[1]),s*sqrt(y[0])-c*sqrt(x[1]))
                hi = c*sqrt(x[1])+s*sqrt(y[1])
                return lo*lo,min(total[1],hi*hi)
            a,b = rotate(a,b),rotate(b,a)
        f,g = [(0,0) if i is None else ranges[i] for i in indices]
        a = a[0]*f[0],a[1]*f[1]
        b = b[0]*g[0],b[1]*g[1]
        total = (max(a[0]+b[0],total[0]*min(f[0],g[0])),
                 min(a[1]+b[1],total[1]*max(f[1],g[1])))
    return total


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
        current = "limits_A" in row
        unit = "A" if current else "W"
        low,high = row["limits_"+unit]
        if (any(type(x) not in (int,float) or not isfinite(x) for x in (low,high))
                or low>high or (not current and low<0)):
            raise ValueError("invalid receiver limits")
        extra = _power(row.get("uncovered_"+unit,0))
        terms,unknown = [],[]
        if "paths" in row:
            for i,(route,weight) in enumerate(_paths(row,domain)):
                if route is None:
                    unknown.append(i)
                terms.append((route,weight))
        for i,sample in enumerate(row.get("samples",[])):
            ray = dict(sample)
            watts = _power(ray.pop("power_W"))
            if any(type(ray.get(k)) not in (int,float) or not isfinite(ray[k])
                   for k in ("wavelength_nm","angle_deg")) or ray["wavelength_nm"]<=0:
                raise ValueError("give finite angle and positive wavelength")
            if ray in channel["samples"]:
                terms.append(([(0,(offset+channel["samples"].index(ray),None))],watts))
            else:
                terms.append((None,watts))
                unknown.append(i)
        total = fsum(abs(w) for path,w in terms if path is not None)
        absent = extra+fsum(abs(w) for path,w in terms if path is None)
        _power(total+absent)
        channels.append({"id":row["id"],"covered_"+unit:total,"uncovered_"+unit:absent,
                         "unmatched_indices":unknown,"limits_"+unit:[low,high],"predicted_"+unit:None})
        weights.append((unit,extra,terms))

    for model in data["models"]:
        for ranges in model["ranges"]:
            if len(ranges)!=start:
                raise ValueError("incomplete box")
            inside = possible = True
            for c,(unit,extra,terms) in zip(channels,weights):
                spans = []
                for path,w in terms:
                    x,y = _bounds(path,ranges)
                    spans.append((w*x,w*y) if w>=0 else (w*y,w*x))
                lo = fsum(x for x,_ in spans)-(extra if unit=="A" else 0)
                hi = fsum(y for _,y in spans)+extra
                a,b = c["predicted_"+unit] or (lo,hi)
                c["predicted_"+unit] = [min(a,lo),max(b,hi)]
                left,right = c["limits_"+unit]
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
