"""Instrument-specific line shapes and nonadaptive multiplexed reservations."""
from itertools import combinations, product
from math import fsum

from .finite_aperture import _number


def grid(instruments, nprocess, cells):
    """Independent constant slit and wavelength biases shared across each meter's rows."""
    dimensions = []
    count = nprocess
    for name,spec in sorted(instruments.items()):
        slit = spec["slit"]
        lo,hi = slit["offset_nm"]
        n,m = slit["width_cells"],slit["offset_cells"]
        if (not all(map(_number,(lo,hi))) or lo>hi or type(n)!=int or type(m)!=int
                or min(n,m)<1 or count*n*m>512):
            raise ValueError("ordered wavelength offsets and positive divisions within 512 joint cells required")
        count *= n*m
        edges = [lo]+[lo+(hi-lo)*i/m for i in range(1,m)]+[hi]
        dimensions.append([(name,dict(width_nm=w,offset_nm=d))
                           for w,d in product(cells(slit["width_nm"],n),zip(edges,edges[1:]))])
    return [dict(row) for row in product(*dimensions)]


def _resources(lot,q):
    resources = q.get("resources",[])
    if not isinstance(resources,list) or any(not isinstance(x,str) or not x.strip() for x in resources):
        raise ValueError("expected a list of exclusive resource names")
    result = {("resource",x) for x in resources}
    if "standard_id" in q:
        result.add(("standard",q["standard_id"]))
    if "instrument" in q:
        result.add(("instrument",q["instrument"]))
    if "plate" in q:
        result.add(("plate",lot,q["plate"]))
    return result


def stations(schedule,meters):
    """Each selector owns a disjoint set of instruments."""
    owners = {}
    for name,station in schedule.get("stations",{}).items():
        instruments = station["instruments"]
        cost,delay = station["switch_cost"],station["switch_s"]
        if ("parallel" not in schedule or not name.strip() or not isinstance(instruments,list)
                or station["active"] not in instruments or not _number(delay) or delay<0
                or type(cost)!=int or cost<0 or type(station.get("manual",False))!=bool):
            raise ValueError("invalid parallel selector, active meter or switching penalty")
        for key in instruments:
            if key in owners or key not in meters:
                raise ValueError("each selector requires distinct registered meters")
            owners[key] = name
    return owners


def validate_calendar(schedule,lots):
    """Check staff and physical standard registration before freezing."""
    parallel = schedule.get("parallel")
    if parallel is not None and (type(parallel)!=int or parallel<1):
        raise ValueError("parallel must count positive operator slots")
    if ("shifts" in schedule or "standards" in schedule) and parallel is None:
        raise ValueError("shifts and standards require parallel scheduling")
    previous = 0
    for shift in schedule.get("shifts",[]):
        start,end = shift["slot_s"]
        n = shift["operators"]
        if (not all(map(_number,(start,end))) or not previous<=start<end
                or type(n)!=int or not 0<=n<=parallel):
            raise ValueError("ordered nonoverlapping shifts with staffing within parallel required")
        previous = end
    for key,spec in schedule.get("standards",{}).items():
        start,end = spec["valid_s"]
        if not key.strip() or not all(map(_number,(start,end))) or not 0<=start<end:
            raise ValueError("name standards with ordered validity windows")
    for lot in lots.values():
        for stage in ("training","candidates","blind"):
            for r in lot.get(stage,[]):
                if "standard_id" in r:
                    if (r.get("role")!="standard" or
                            r["standard_id"] not in schedule.get("standards",{})):
                        raise ValueError("register a known standard only for standard readings")
                    if stage=="training" and not _valid_standard(schedule,r):
                        raise ValueError("training standard outside certified interval")
                elif r.get("role")=="standard" and "standards" in schedule:
                    raise ValueError("identify every physical standard")


def _valid_standard(schedule,row):
    if "standard_id" not in row:
        return True
    start,end = schedule["standards"][row["standard_id"]]["valid_s"]
    t,d = row["time_s"],row.get("duration_s",0)
    return _number(t) and _number(d) and d>=0 and start<=t-d and t<=end


def _staffed(schedule,work):
    # Load can rise at a task start, capacity can drop at any shift end.
    events = {a for a,b in work}
    if "shifts" in schedule:
        events.update(s["slot_s"][1] for s in schedule["shifts"])
    for t in events:
        capacity = schedule["parallel"]
        if "shifts" in schedule:
            capacity = sum(s["operators"] for s in schedule["shifts"]
                           if s["slot_s"][0]<=t<s["slot_s"][1])
        if sum(a<=t<b for a,b in work)>capacity:
            return False
    return True


def choose(conflicts,boxes,quotes,budget,horizon,partitions,schedule):
    """Minimize the worst remaining conflict weight across joint reading bins."""
    from .film_yield import _scale
    parallel = schedule["parallel"]
    if type(parallel)!=int or parallel<1:
        raise ValueError("parallel must count positive operator slots")
    owners = stations(schedule,boxes[0]["gain"]["meters"])

    def switches(keys):
        ready = {}
        changes = []
        for k in sorted(keys,key=lambda k:slots[k][0]):
            meter = quotes[k][1].get("instrument")
            if meter not in owners:
                continue
            name = owners[meter]
            spec = schedule["stations"][name]
            end,previous = ready.get(name,(schedule["start_s"],spec["active"]))
            start,finish = slots[k]
            if previous!=meter:
                start -= spec["switch_s"]
                changes.append(dict(station=name,before=k,previous=previous,active=meter,
                                    slot_s=[start,slots[k][0]],cost=spec["switch_cost"]))
            if start<end:
                return None
            ready[name] = finish,meter
        return changes

    slots = {}
    resources = {}
    outcomes = {}
    expired = []
    for key,(lot,q) in quotes.items():
        if not _valid_standard(schedule,q):
            expired.append(key)
            continue
        resources[key] = _resources(lot,q)
        start,end = q["time_s"]-q["duration_s"],q["time_s"]
        if start<schedule["start_s"] or end>schedule["deadline_s"] or q["cost"]>budget:
            continue
        slots[key] = [start,end]
        d = q["halfwidth"]
        windows = [_scale(q,b["unscaled"][key],b["gain"]) for b in boxes]
        a = min(l for l,h in windows)-d
        z = max(h for l,h in windows)+d
        edges = [a]+[a+(z-a)*j/partitions for j in range(1,partitions)]+[z]
        outcomes[key] = {frozenset(i for i,(x,y) in enumerate(windows) if x-d<=h and y+d>=l)
                         for l,h in zip(edges,edges[1:])}

    def feasible(keys):
        booked = [quotes[k][1]["booking"] for k in keys if "booking" in quotes[k][1]]
        if len(set(booked))!=len(booked):
            return False
        for t in (slots[k][0] for k in keys):
            active = [k for k in keys if slots[k][0]<=t<slots[k][1]]
            if len(active)>parallel or any(resources[i]&resources[j] for i,j in combinations(active,2)):
                return False
        return True

    current = fsum(w for i,j,w in conflicts)
    best = current,0,schedule["start_s"],()
    if current:
        for n in range(1,min(horizon,len(slots))+1):
            for keys in combinations(sorted(slots),n):
                cost = sum(quotes[k][1]["cost"] for k in keys)
                if cost>budget or not feasible(keys):
                    continue
                changes = switches(keys)
                if changes is None:
                    continue
                work = [slots[k] for k in keys]
                work.extend(c["slot_s"] for c in changes
                            if schedule["stations"][c["station"]].get("manual",False))
                if not _staffed(schedule,work):
                    continue
                cost += sum(change["cost"] for change in changes)
                if cost>budget:
                    continue
                # Marginal forecasts are a conservative planning cover. Actual
                # receipts refit shared gain strips inside each process cell.
                states = {frozenset(range(len(boxes)))}
                for k in keys:
                    states = {s&o for s in states for o in outcomes[k] if s&o}
                worst = max(fsum(w for i,j,w in conflicts if i in s and j in s) for s in states)
                best = min(best,(worst,cost,max(slots[k][1] for k in keys),keys))
    worst,cost,end,keys = best
    design = dict(selected=list(keys),slots_s={k:slots[k] for k in keys},cost=cost,
                end_s=end,conflict_weight=current,worst=worst,remaining=budget)
    if expired:
        design["invalid_standard_slots"] = sorted(expired)
    if owners:
        design["switches"] = switches(keys)
    return design
