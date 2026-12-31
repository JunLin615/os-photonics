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
    if "instrument" in q:
        result.add(("instrument",q["instrument"]))
    if "plate" in q:
        result.add(("plate",lot,q["plate"]))
    return result


def choose(conflicts,boxes,quotes,budget,horizon,partitions,schedule):
    """Minimize the worst remaining conflict weight across joint reading bins."""
    from .film_yield import _scale
    parallel = schedule["parallel"]
    if type(parallel)!=int or parallel<1:
        raise ValueError("parallel must count positive operator slots")
    slots = {}
    resources = {}
    outcomes = {}
    for key,(lot,q) in quotes.items():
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
                # Marginal forecasts are a conservative planning cover. Actual
                # receipts refit shared gain strips inside each process cell.
                states = {frozenset(range(len(boxes)))}
                for k in keys:
                    states = {s&o for s in states for o in outcomes[k] if s&o}
                worst = max(fsum(w for i,j,w in conflicts if i in s and j in s) for s in states)
                best = min(best,(worst,cost,max(slots[k][1] for k in keys),keys))
    worst,cost,end,keys = best
    return dict(selected=list(keys),slots_s={k:slots[k] for k in keys},cost=cost,
                end_s=end,conflict_weight=current,worst=worst,remaining=budget)
