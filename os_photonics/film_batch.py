"""Finite shared chamber schedules with selective masks and linear rate drift."""
from itertools import combinations, product
from functools import lru_cache

from . import film_grid
from .finite_aperture import _number


def solve(*, source, plates, catalog, capacity, max_states, cost_unit, per_s,
          flip_s, flip_cost, change_s, change_cost, transitions):
    """Search no-idle runs. Each plate has two substrate-outward chains."""
    def nonnegative(x):
        return _number(x) and x >= 0

    if (not source.strip() or not cost_unit.strip() or not plates or not catalog
            or any(type(x)!=int or x<1 for x in (capacity,max_states))
            or not all(map(nonnegative,(per_s,flip_s,flip_cost,change_s,change_cost)))):
        raise ValueError("supply source, units, positive budgets and nonnegative times and charges")
    for key,m in catalog.items():
        if (not key.strip() or set(m)!={"layer","per_layer","per_nm","setup","rate_nm_s","drift_per_s"}
                or not all(nonnegative(m[k]) for k in ("per_layer","per_nm","setup","rate_nm_s"))
                or not m["rate_nm_s"] or not _number(m["drift_per_s"])):
            raise ValueError("use catalog layers with costs, positive rates and fractional drift")
    for a,row in transitions.items():
        for b,v in row.items():
            if (a not in catalog or b not in catalog or
                    v is not None and (set(v)!={"cost","time_s"} or not all(map(nonnegative,v.values())))):
                raise ValueError("use directed catalog transitions or null")

    names = list(plates)
    chains = []
    specs = []
    @lru_cache(None)
    def assess(i, thickness):
        groups = [str(j) for j in range(len(thickness))]
        return film_grid.solve(source=source,stack=specs[i],groups=groups,max_boxes=1,
                               ticks_nm={k:[d] for k,d in zip(groups,thickness)},
                               bands=plates[names[i]]["bands"])

    setup = set()
    for i,(name,p) in enumerate(plates.items()):
        if (not name.strip() or set(p)!={"substrate","front","back","bands","max_flips","deadline_s"}
                or {"layers","back_layers"} & p["substrate"].keys()
                or type(p["max_flips"])!=int or p["max_flips"]<0 or not nonnegative(p["deadline_s"])):
            raise ValueError("supply named plates with face chains, deadline and flip limit")
        n = len(p["front"])
        slots = p["front"]+p["back"]
        if not slots or any(k not in catalog or not nonnegative(d) or not d for k,d in slots):
            raise ValueError("use catalog material and positive nominal nm per slot")
        setup.update(k for k,d in slots)
        layers = [catalog[k]["layer"] for k,d in slots]
        stack = dict(p["substrate"],layers=layers[:n])
        if p["back"]:
            stack["back_layers"] = layers[n:]
        specs.append(stack)
        assess(i,tuple(d for k,d in slots))  # validate even unreachable stacks
        chains.append((list(range(n-1,-1,-1)),list(range(n,len(slots)))))
    fixed = sum(catalog[k]["setup"] for k in sorted(setup))

    def options(state):
        # State per plate = progress on each face, previous face, flips, actual nm.
        ready = {}
        for i,(front,back,last,flips,ds) in enumerate(state):
            p = plates[names[i]]
            for side,pos in enumerate((front,back)):
                turn = last is not None and last!=side
                if pos<len(chains[i][side]) and flips+turn<=p["max_flips"]:
                    j = chains[i][side][pos]
                    slot = (p["front"]+p["back"])[j]
                    ready.setdefault(tuple(slot),{}).setdefault(i,[]).append((i,side,j,turn))
        for slot,eligible in ready.items():
            for size in range(min(capacity,len(eligible)),0,-1):
                for selected in combinations(eligible.values(),size):
                    for group in product(*selected):
                        yield slot,group

    best = uncertain = failed = None
    visited = 0
    counts = dict(passed=0,failed=0,unresolved=0)
    initial = [(0,0,None,0,(None,)*(len(a)+len(b))) for a,b in chains]
    def children(state,path,time,cost):
        for (key,d),group in options(state):
            material = catalog[key]
            prev = path[-1]["material"] if path else None
            switch = dict(time_s=0,cost=0)
            if prev is not None:
                default = switch if prev==key else dict(time_s=change_s,cost=change_cost)
                switch = transitions.get(prev,{}).get(key,default)
                if switch is None:
                    yield None
                    continue
            turns = sum(turn for i,side,j,turn in group)
            start = time+switch["time_s"]+turns*flip_s
            end = start+d/material["rate_nm_s"]
            if any(end>plates[names[i]]["deadline_s"] for i,side,j,turn in group):
                yield None
                continue
            drift = material["drift_per_s"]
            if 1+end*drift<=0:
                yield None
                continue
            actual = d*(1+drift*(start+end)/2)
            charge = (switch["cost"]+turns*flip_cost+(end-time)*per_s+
                      material["per_layer"]+material["per_nm"]*d)
            new = state.copy()
            targets = {}
            for i,side,j,turn in group:
                a,b,last,f,ds = state[i]
                new[i] = (a+(side==0),b+side,side,f+turn,ds[:j]+(actual,)+ds[j+1:])
                targets[names[i]] = dict(face=("front","back")[side],index=j,flip=turn)
            run = dict(material=key,targets=targets,start_s=start,end_s=end,nominal_nm=d,
                       actual_nm=actual,cost=charge)
            yield new,path+[run],end,cost+charge
    # Suspend sibling generation so an enormous mask set need not fit in RAM.
    pending = [(fixed,iter([(initial,[],0.,fixed)]))]
    while pending and visited<max_states:
        try:
            item = next(pending[-1][1])
        except StopIteration:
            pending.pop()
            continue
        visited += 1
        if item is None:
            continue
        state,path,time,cost = item
        if all(None not in s[-1] for s in state):
            reports = {names[i]:assess(i,s[-1]) for i,s in enumerate(state)}
            result = dict(cost=cost,finish_s=time,runs=path,checks=reports,
                          thickness_nm={names[i]:list(s[-1]) for i,s in enumerate(state)})
            if any(r["counts"]["fail"] for r in reports.values()):
                counts["failed"] += 1
                if failed is None or cost<failed["cost"]:
                    failed = result
            elif any(r["counts"]["unresolved"] for r in reports.values()):
                counts["unresolved"] += 1
                if uncertain is None or cost<uncertain["cost"]:
                    uncertain = result
            else:
                counts["passed"] += 1
                if best is None or cost<best["cost"]:
                    best = result
            continue
        pending.append((cost,children(state,path,time,cost)))
    lower = min([r["cost"] for r in (best,uncertain) if r]+[base for base,_ in pending],default=None)
    return dict(source=source,cost_unit=cost_unit,setup_cost=fixed,visited=visited,
                status="partial" if pending or uncertain else "classified",
                open_prefixes=len(pending),counts=counts,best=best,failed=failed,unresolved=uncertain,
                minimum_cost=[lower,best["cost"] if best else None])


def example():
    job = film_grid.route_example()
    catalog = {k:dict(v,rate_nm_s=10,drift_per_s=.001) for k,v in job["catalog"].items()}
    plate = dict(substrate=job["substrate"],front=[["H",60],["L",60]],back=[["L",60]],
                 bands=job["bands"],max_flips=2,deadline_s=35)
    return dict(source="synthetic shared chamber",plates=dict(part=plate,witness=dict(plate,back=[],
                substrate=dict(substrate_n=1.5))),catalog=catalog,capacity=2,max_states=500,
                cost_unit=job["cost_unit"],per_s=.1,flip_s=1,flip_cost=.25,
                change_s=2,change_cost=2,transitions={"H":{"L":None}})
