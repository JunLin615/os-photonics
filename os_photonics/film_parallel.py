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
    if type(schedule.get("audit_training",False))!=bool or schedule.get("audit_training") and parallel is None:
        raise ValueError("audit_training requires parallel scheduling and a boolean")
    named = _named(schedule)
    if "handover_s" in schedule and (not named or not _number(schedule["handover_s"])
                                     or schedule["handover_s"]<=0):
        raise ValueError("register positive handover seconds and named shifts")
    if "relay_s" in schedule:
        cuts = schedule["relay_s"]
        if ("handover_s" not in schedule or not isinstance(cuts,list)
                or any(not _number(t) or not any(s["slot_s"][0]<t<s["slot_s"][1]
                       for s in schedule["shifts"]) for t in cuts) or cuts!=sorted(set(cuts))):
            raise ValueError("ordered distinct intra-shift relay times require named handover")
    if "flexible" in schedule and (parallel is None or type(schedule["flexible"])!=bool):
        raise ValueError("flexible reservations require parallel scheduling and a boolean")

    def validate_task(task):
        _skills(task.get("skills",[]))
        if "operator" in task and (not isinstance(task["operator"],str) or not task["operator"].strip()):
            raise ValueError("identify a named operator")
        if ("skills" in task or "operator" in task) and not named:
            raise ValueError("register named staff for skill or operator requirements")

    for spec in schedule.get("stations",{}).values():
        validate_task(spec)
        if ("skills" in spec or "operator" in spec) and not spec.get("manual"):
            raise ValueError("only manual switches can require staff")
    previous = 0
    for shift in schedule.get("shifts",[]):
        start,end = shift["slot_s"]
        n = shift["operators"]
        if (not all(map(_number,(start,end))) or not previous<=start<end
                or type(n)!=int or not 0<=n<=parallel):
            raise ValueError("ordered nonoverlapping shifts with staffing within parallel required")
        if named:
            staff = shift.get("staff")
            if not isinstance(staff,dict) or len(staff)!=n:
                raise ValueError("register all shift operators and their skills")
            for name,skills in staff.items():
                if not isinstance(name,str) or not name.strip():
                    raise ValueError("identify each operator")
                _skills(skills)
        previous = end
    for key,spec in schedule.get("standards",{}).items():
        start,end = spec["valid_s"]
        if not key.strip() or not all(map(_number,(start,end))) or not 0<=start<end:
            raise ValueError("name standards with ordered validity windows")
    for lot in lots.values():
        for stage in ("training","candidates","blind"):
            for r in lot.get(stage,[]):
                if stage!="blind":
                    validate_task(r)
                    if stage=="training" and ("skills" in r or "operator" in r) and not schedule.get("audit_training"):
                        raise ValueError("training operator constraints require occupancy audit")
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


def _skills(items):
    if not isinstance(items,list) or any(not isinstance(x,str) or not x.strip() for x in items):
        raise ValueError("skills must be a list of names")
    return set(items)


def _named(schedule):
    return any("staff" in s for s in schedule.get("shifts",[]))


def _assign(staff,tasks):
    """Bipartite maximum matching, including reassignment of earlier jobs."""
    eligible = [[p for p in sorted(staff) if _skills(task.get("skills",[]))<=set(staff[p])
                 and task.get("operator",p)==p] for _,_,task in tasks]
    owners = {}

    def claim(i,seen):
        for p in eligible[i]:
            if p in seen:
                continue
            seen.add(p)
            if p not in owners or claim(owners[p],seen):
                owners[p] = i
                return True
        return False

    if not all(claim(i,set()) for i in range(len(tasks))):
        return None
    return [dict(operator=p,task=tasks[i][1]) for p,i in sorted(owners.items())]


def _handover(schedule,work,locked):
    """Allow a new lead at shift boundaries and registered intra-shift cuts."""
    delay = schedule.get("handover_s",0)
    shifts = schedule["shifts"]
    occupied = list(locked)
    tasks = []
    for (a,b),job,task in work:
        if a==b or any(entry["task"]==job for entry in locked):
            continue
        clock = a
        for shift in shifts:
            l,h = shift["slot_s"]
            start,end = max(l,a),min(h,b)
            if start>=end:
                continue
            if start!=clock:
                return None
            clock = end
            staff = shift["staff"]
            people = [p for p in sorted(staff) if task.get("operator",p)==p
                      and _skills(task.get("skills",[]))<=set(staff[p])]
            if not people:
                return None
            cuts = [start]+[t for t in schedule.get("relay_s",[]) if start<t<end]+[end]
            for u,v in zip(cuts,cuts[1:]):
                tasks.append((u,v,job,people,u>a))
        if clock!=b:
            return None

    def free(entry):
        a,b = entry["slot_s"]
        return all(other["operator"]!=entry["operator"] or
                   other["slot_s"][0]>=b or other["slot_s"][1]<=a for other in occupied)

    def visit(index,lead=None,since=None):
        if index==len(tasks):
            return True
        a,b,job,people,continuing = tasks[index]
        for p in sorted(people,key=lambda p:"relay_s" in schedule and continuing and p!=lead):
            entry = dict(operator=p,task=job,slot_s=[a,b])
            if not free(entry):
                continue
            overlap = continuing and lead!=p
            if overlap:
                first = a-delay
                if (first<since or first<tasks[index-1][0] and "relay_s" not in schedule
                        or first>=a or any(p not in previous[3]
                        for previous in tasks[:index] if previous[2]==job and previous[1]>first)):
                    continue
                join = dict(operator=p,task=job,slot_s=[first,a],handover=True)
                if not free(join):
                    continue
                occupied.append(join)
            occupied.append(entry)
            if visit(index+1,p,a if not continuing or overlap else since):
                return True
            occupied.pop()
            if overlap:
                occupied.pop()
        return False

    if visit(0):
        cuts = sorted({t for entry in occupied for t in entry["slot_s"]})
        result = []
        for a,b in zip(cuts,cuts[1:]):
            assignments = [{k:v for k,v in entry.items() if k!="slot_s"}
                           for entry in occupied if entry["slot_s"][0]<=a<entry["slot_s"][1]]
            if assignments:
                result.append(dict(slot_s=[a,b],assignments=assignments))
        return result


def _staffed(schedule,work,locked=()):
    if "handover_s" in schedule:
        return _handover(schedule,work,locked)
    events = {t for (a,b),_,_ in work for t in (a,b)}
    events.update(t for entry in locked for t in entry["slot_s"])
    shifts = schedule.get("shifts",[])
    events.update(t for s in shifts for t in s["slot_s"])
    result = []
    cuts = sorted(events)
    for t,end in zip(cuts,cuts[1:]):
        jobs = [item for item in work if item[0][0]<=t<item[0][1]]
        if not jobs:
            continue
        shift = next((s for s in shifts if s["slot_s"][0]<=t<s["slot_s"][1]),None)
        capacity = shift["operators"] if shift else (0 if "shifts" in schedule else schedule["parallel"])
        if len(jobs)>capacity:
            return None
        if shift and "staff" in shift:
            for entry in locked:
                if entry["slot_s"][0]<=t<entry["slot_s"][1]:
                    jobs = [(slot,job,dict(task,operator=entry["operator"]) if job==entry["task"] else task)
                            for slot,job,task in jobs]
            assignments = _assign(shift["staff"],jobs)
            if assignments is None:
                return None
            result.append(dict(slot_s=[t,end],assignments=assignments))
    return result


def _plan(schedule,owners,quotes,slots,keys,locked=()):
    ready,changes,work = {},[],[]
    for k in sorted(keys,key=lambda k:slots[k][0]):
        lot,q = quotes[k]
        work.append((slots[k],dict(lot=lot,id=q["id"],kind="scan"),q))
        meter = q.get("instrument")
        if meter not in owners:
            continue
        name = owners[meter]
        spec = schedule["stations"][name]
        end,previous = ready.get(name,(schedule["start_s"],spec["active"]))
        start,finish = slots[k]
        if previous!=meter:
            start -= spec["switch_s"]
            switch = [start,slots[k][0]]
            changes.append(dict(station=name,before=k,previous=previous,active=meter,
                                slot_s=switch,cost=spec["switch_cost"]))
            if spec.get("manual"):
                work.append((switch,dict(lot=lot,id=q["id"],kind="switch"),spec))
        if start<end:
            return None
        ready[name] = finish,meter
    staff = _staffed(schedule,work,locked)
    if staff is not None:
        plan = {}
        if owners:
            plan["switches"] = changes
        if _named(schedule):
            plan["staffing"] = staff
        return plan


def audit(schedule,lots,meters):
    """Replay training from clock zero and verify selector state at handoff."""
    owners = stations(schedule,meters)
    quotes,slots,resources = {},{},{}
    for name,lot in sorted(lots.items()):
        for row in lot.get("training",[]):
            t,d = row.get("time_s"),row.get("duration_s")
            if not all(map(_number,(t,d))) or not 0<d<=t<=schedule["start_s"] or t-d==t:
                raise ValueError("audit requires recorded training slots before planning")
            key = (name,row["id"])
            quotes[key] = name,row
            slots[key] = [t-d,t]
            resources[key] = _resources(name,row)
    for i,j in combinations(slots,2):
        if (max(slots[i][0],slots[j][0])<min(slots[i][1],slots[j][1])
                and resources[i]&resources[j]):
            raise ValueError("training double-booked a physical resource")
    original = {}
    for name,spec in schedule.get("stations",{}).items():
        if spec.get("initial") not in spec["instruments"]:
            raise ValueError("record each station's initial meter for audit")
        original[name] = dict(spec,active=spec["initial"])
    plan = _plan(dict(schedule,start_s=0,stations=original),owners,quotes,slots,slots)
    if plan is None:
        raise ValueError("infeasible historical occupancy or staffing")
    active = {name:s["active"] for name,s in original.items()}
    for change in plan.get("switches",[]):
        active[change["station"]] = change["active"]
        change["before"] = list(change["before"])
    if any(schedule["stations"][k]["active"]!=v for k,v in active.items()):
        raise ValueError("historical selector state disagrees with planning start")
    return dict(plan,scans=[dict(lot=k,id=i,slot_s=slot) for (k,i),slot in slots.items()])


def choose(conflicts,boxes,quotes,budget,horizon,partitions,schedule):
    """Minimize the worst remaining conflict weight across joint reading bins."""
    from .film_yield import _scale
    parallel = schedule["parallel"]
    if type(parallel)!=int or parallel<1:
        raise ValueError("parallel must count positive operator slots")
    owners = stations(schedule,boxes[0]["gain"]["meters"])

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
                plan = _plan(schedule,owners,quotes,slots,keys)
                if plan is None:
                    continue
                cost += sum(change["cost"] for change in plan.get("switches",[]))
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
    design.update(_plan(schedule,owners,quotes,slots,keys))
    return design
