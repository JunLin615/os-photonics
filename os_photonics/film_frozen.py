"""Freeze once. Condition registered observations without solving optics again."""
from hashlib import sha256
import json

from . import film_acquisition as raw, film_yield as model, film_map

_SCHEMA = "wafer-campaign/1"
_BATCH = "wafer-campaign/2"
_CALENDAR = "wafer-campaign/3"


def _schema(schedule,boxes,study,history):
    if ("relay_s" in schedule or any("replacements" in e.get("amend",{}) for e in history)
            or any("refine" in r for lot in study["lots"].values()
                   for stage in ("training","blind","candidates") for r in lot.get(stage,[]))):
        return "wafer-campaign/6"
    if ("handover_s" in schedule or schedule.get("flexible") or
            any("scan" in r for lot in study["lots"].values()
                for stage in ("training","blind","candidates") for r in lot.get(stage,[]))):
        return "wafer-campaign/5"
    if (schedule.get("audit_training") or any("staff" in s for s in schedule.get("shifts",[]))
            or any("rebook" in event for event in history)
            or any(r.get("integrate_gain") for lot in study["lots"].values()
                   for stage in ("training","blind","candidates") for r in lot.get(stage,[]))):
        return "wafer-campaign/4"
    if ("shifts" in schedule or "standards" in schedule or
            any(st.get("manual") for st in schedule.get("stations",{}).values()) or
            boxes and any("times_s" in g for g in boxes[0]["gain"].get("groups",{}).values())):
        return _CALENDAR
    return _BATCH if "parallel" in schedule else _SCHEMA


def _digest(packet):
    return sha256(json.dumps(packet,sort_keys=True,allow_nan=False).encode()).hexdigest()


def _quotes(study):
    return {q["id"]:(name,q) for name,lot in study["lots"].items() for q in lot["candidates"]}


def _seal(study,boxes,history,budget,schedule,quotes,pending=(),training_audit=None):
    held = raw._specs(study["lots"],"blind")
    for b in boxes:
        b["forecast"] = {}
        for (lot,key),r in held.items():
            b["forecast"].setdefault(lot,{})[key] = model._scale(r,b["targets"][lot][key],b["gain"])
    parallel = "parallel" in schedule
    bounds = design = None
    if boxes:
        bounds = model._summary(boxes,study["units"],study["missing"])
        if pending:
            design = dict(selected=list(pending),reserved=True)
        else:
            design = model._choose(boxes,study["units"],quotes,budget,study["horizon"],
                               True,study["reading_cells"],schedule)
    if parallel:
        registered = _quotes(study)
        for b in boxes:
            b["offers"] = {k:model._scale(registered[k][1],b["unscaled"][k],b["gain"])
                           for k in design["selected"]}
    elif design and design["selected"]:
        key = design["selected"]
        for b in boxes:
            b["offer"] = model._scale(quotes[key][1],b["unscaled"][key],b["gain"])
    else:
        for b in boxes:
            b.pop("offer",None)
    packet = dict(schema=_schema(schedule,boxes,study,history),study=study,boxes=boxes,history=history,design=design,
                  remaining=budget,schedule=schedule,available=sorted(quotes),bounds=bounds,
                  status="outer_cover" if boxes else "inconsistent_training")
    if training_audit is not None:
        packet["training_audit"] = training_audit
    return dict(packet=packet,prediction_sha256=_digest(packet))


def freeze(study,boxes):
    from .film_parallel import audit, stations, validate_calendar
    validate_calendar(study["schedule"],study["lots"])
    for lot in study["lots"].values():
        ids = [r["id"] for stage in ("training","candidates","blind") for r in lot.get(stage,[])]
        if len(ids)!=len(set(ids)):
            raise ValueError("distinct training, purchase and blind IDs required in each lot")
    quotes = _quotes(study)
    meters = study.get("instruments") or (boxes[0]["gain"]["meters"] if boxes else {})
    training = None
    if study["schedule"].get("audit_training"):
        training = audit(study["schedule"],study["lots"],meters)
    elif "stations" in study["schedule"]:
        stations(study["schedule"],meters)
    for _,q in quotes.values():
        if "refund" in q and ("parallel" not in study["schedule"] or
                type(q["refund"])!=int or not 0<=q["refund"]<=q["cost"]):
            raise ValueError("parallel missed-slot refund must be within quote cost")
        if "booking" in q and not q["booking"].strip():
            raise ValueError("identify mutually exclusive slots")
    return _seal(study,boxes,[],study["budget"],study["schedule"],quotes,training_audit=training)


def verify(archive,expected_prediction):
    packet = archive["packet"]
    schema = _schema(packet["schedule"],packet["boxes"],packet["study"],packet["history"])
    if (packet["schema"]!=schema or expected_prediction!=archive["prediction_sha256"]
            or expected_prediction!=_digest(packet) or not packet["boxes"]):
        raise ValueError("expected a feasible unchanged frozen prediction")
    return packet


def update(*,archive,expected_prediction,receipt_csv=None,source,permission,missed=None,resolved_s=None):
    """Condition one purchase or a nonempty subset of a reserved batch."""
    packet = verify(archive,expected_prediction)
    study,design = packet["study"],packet["design"]
    key = design["selected"]
    if not key or not source.strip() or not permission.strip():
        raise ValueError("need selected purchase and provenance")
    all_quotes = _quotes(study)
    if "parallel" in packet["schedule"]:
        return _receive(packet,expected_prediction,receipt_csv,source,permission,all_quotes,
                        [] if missed is None else missed,resolved_s)
    if missed is not None or resolved_s is not None or receipt_csv is None:
        raise ValueError("serial campaign requires a receipt without batch options")
    lot,q = all_quotes[key]
    row = raw._read(receipt_csv,{(lot,key):q})[lot,key]
    boxes = []
    for b in packet["boxes"]:
        gain = model._fit(b["gain"],b["unscaled"][key],row)
        if gain is not None:
            boxes.append(dict(b,gain=gain))
    quotes = {k:all_quotes[k] for k in packet["available"] if k!=key and
              ("booking" not in q or all_quotes[k][1].get("booking")!=q["booking"])}
    history = packet["history"]+[dict(parent=expected_prediction,design=design,
        source=source,permission=permission,raw=receipt_csv,limits=row["limits"],
        overrun=(row["limits"][1]-row["limits"][0])/2>q["halfwidth"])]
    return _seal(study,boxes,history,packet["remaining"]-q["cost"],
                 dict(packet["schedule"],start_s=q["time_s"]),quotes)


def _commit(schedule,design):
    stations = dict(schedule.get("stations",{}))
    for change in design.get("switches",[]):
        name = change["station"]
        stations[name] = dict(stations[name],active=change["active"])
    schedule = dict(schedule,start_s=design["end_s"])
    if stations:
        schedule["stations"] = stations
    return schedule


def _reserved(schedule,design):
    return dict(origin=schedule,plan=design,clock_s=schedule["start_s"])


def _attach(result,reservation):
    if reservation and result["packet"]["boxes"]:
        result["packet"]["reservation"] = reservation
        result["prediction_sha256"] = _digest(result["packet"])
    return result


def amend(*,archive,expected_prediction,times_s,now_s,source,permission,replacements=None):
    """Move or exchange only unstarted orders. Times use post-exchange IDs."""
    from copy import deepcopy
    from itertools import combinations
    from .finite_aperture import _number
    from .film_parallel import stations,_valid_standard,_resources,_plan
    packet = verify(archive,expected_prediction)
    design = packet["design"]
    pending = design["selected"]
    replacements = {} if replacements is None else replacements
    if (not packet["schedule"].get("flexible") or not pending or
            not isinstance(times_s,dict) or not isinstance(replacements,dict)
            or not (times_s or replacements) or not replacements.keys()<=set(pending)
            or not source.strip() or not permission.strip()):
        raise ValueError("need flexible selected reservations and amendment provenance")
    batch = packet.get("reservation") or _reserved(packet["schedule"],design)
    old,schedule = batch["plan"],batch["origin"]
    if not _number(now_s) or not batch["clock_s"]<=now_s<=schedule["deadline_s"]:
        raise ValueError("amendment precedes past activity or exceeds deadline")
    study = deepcopy(packet["study"])
    quotes = _quotes(study)
    keys = old["selected"]
    slots = dict(old["slots_s"])
    fixed = {k for k,(a,b) in slots.items() if a<now_s}
    fixed.update(c["before"] for c in old.get("switches",[]) if c["slot_s"][0]<now_s)
    available = set(packet["available"])-set(keys)
    if (fixed.intersection(replacements) or len(set(replacements.values()))!=len(replacements)
            or not set(replacements.values())<=available):
        raise ValueError("exchange only untouched orders for distinct unused quotes")
    keys = [replacements.get(k,k) for k in keys]
    pending = [replacements.get(k,k) for k in pending]
    booked = [quotes[k][1]["booking"] for k in keys if "booking" in quotes[k][1]]
    if len(set(booked))!=len(booked) or not times_s.keys()<=set(pending):
        raise ValueError("duplicate booking or nonpending adjustment")
    for k in replacements:
        del slots[k]
    changes = {k:quotes[k][1]["time_s"] for k in replacements.values()}
    changes.update(times_s)
    for k,t in changes.items():
        q = quotes[k][1]
        if (k in fixed or not _number(t) or
                not now_s<=t-q["duration_s"]<t<=schedule["deadline_s"]):
            raise ValueError("cannot move started work or create a past scan")
        q["time_s"] = t
        slots[k] = [t-q["duration_s"],t]
        if not _valid_standard(schedule,q):
            raise ValueError("standard outside certificate")
    for i,j in combinations(keys,2):
        if (max(slots[i][0],slots[j][0])<min(slots[i][1],slots[j][1])
                and _resources(*quotes[i])&_resources(*quotes[j])):
            raise ValueError("double-booked reservation resource")
    locked = [dict(entry,slot_s=part["slot_s"]) for part in old.get("staffing",[])
              for entry in part["assignments"] if entry["task"]["id"] in fixed]
    owners = stations(schedule,packet["boxes"][0]["gain"]["meters"])
    plan = _plan(schedule,owners,quotes,slots,keys,locked)

    def immutable(p):
        return {c["before"]:c for c in p.get("switches",[])
                if c["slot_s"][0]<now_s or c["before"] in fixed}

    if plan is None or immutable(old)!=immutable(plan):
        raise ValueError("cannot preserve occupied stations, switches and staffing")
    cost = sum(quotes[k][1]["cost"] for k in keys)+sum(c["cost"] for c in plan.get("switches",[]))
    remaining = packet["remaining"]-cost+(old["cost"] if design.get("reserved") else 0)
    if remaining<0:
        raise ValueError("amended switches exceed budget")
    plan.update(selected=keys,slots_s=slots,cost=cost,end_s=max(b for a,b in slots.values()))
    history = packet["history"]+[dict(parent=expected_prediction,design=design,previous=old,
        source=source,permission=permission,amend=dict(now_s=now_s,times_s=dict(times_s)))]
    history[-1]["revised"] = plan
    if replacements:
        history[-1]["amend"]["replacements"] = dict(replacements)
    result = _seal(study,deepcopy(packet["boxes"]),history,remaining,_commit(schedule,plan),
                   {k:quotes[k] for k in sorted(available-set(keys))},
                   pending,packet.get("training_audit"))
    return _attach(result,dict(origin=schedule,plan=plan,clock_s=now_s))


def _receive(packet,digest,text,source,permission,quotes,missed,resolved_s):
    from .finite_aperture import _number
    design = packet["design"]
    selected = design["selected"]
    available = set(packet["available"])
    budget,schedule = packet["remaining"],packet["schedule"]
    if not design.get("reserved"):
        # Commit the entire reservation before looking at any received value.
        budget -= design["cost"]
        schedule = _commit(schedule,design)
        available.difference_update(selected)
    reservation = packet.get("reservation")
    if schedule.get("flexible") and not reservation:
        reservation = _reserved(packet["schedule"],design)
    if resolved_s is not None and not reservation:
        if not _number(resolved_s) or resolved_s<schedule["start_s"]:
            raise ValueError("resolution clock must be at or after batch end and prior updates")
        schedule = dict(schedule,start_s=resolved_s)
    if (not isinstance(missed,list) or any(k not in selected for k in missed)
            or len(set(missed))!=len(missed) or (not missed and text is None)):
        raise ValueError("identify distinct outstanding no-shows or supply readings")
    budget += sum(quotes[k][1].get("refund",0) for k in missed)
    received = {}
    if text is not None:
        allowed = {(quotes[k][0],k):quotes[k][1] for k in selected if k not in missed}
        names = {(lot,k) for lot,k,*_ in raw._rows(text,raw._READINGS)}
        if not names or not names<=allowed.keys():
            raise ValueError("only outstanding batch readings are accepted")
        received = raw._read(text,{k:allowed[k] for k in names})
    # Only a real receipt exhausts its alternative booking. The reserved
    # batch still prevents all replanning until every slot is accounted for.
    bookings = {r["booking"] for r in received.values() if "booking" in r}
    available = {k for k in available if quotes[k][1].get("booking") not in bookings}
    boxes = []
    for b in packet["boxes"]:
        gain = b["gain"]
        for lot,k in sorted(received):
            gain = model._fit(gain,b["unscaled"][k],received[lot,k])
            if gain is None:
                break
        else:
            boxes.append(dict(b,gain=gain))
    pending = [k for k in selected if k not in missed and (quotes[k][0],k) not in received]
    history = packet["history"]+[dict(parent=digest,design=design,source=source,permission=permission,
        raw=text,pending=pending,overrun=[k for (_,k),r in received.items()
            if (r["limits"][1]-r["limits"][0])/2>r["halfwidth"]])]
    if missed:
        history[-1]["refunds"] = {k:quotes[k][1].get("refund",0) for k in missed}
    if resolved_s is not None:
        history[-1]["resolved_s"] = resolved_s
    if reservation:
        clock = max([reservation["clock_s"]]+[quotes[k][1]["time_s"] for k in selected if k not in pending])
        if resolved_s is not None:
            if not _number(resolved_s) or resolved_s<clock:
                raise ValueError("resolution predates completed scans or reservation clock")
            clock = resolved_s
        reservation = dict(reservation,clock_s=clock)
        history[-1]["resolved_s"] = clock
        schedule = dict(schedule,start_s=max(clock,schedule["start_s"]))
    result = _seal(packet["study"],boxes,history,budget,schedule,
                 {k:quotes[k] for k in available},pending,packet.get("training_audit"))
    return _attach(result,reservation if pending else None)


def rebook(*,archive,expected_prediction,times_s,now_s,source,permission):
    """Move uncommitted parallel quotes without changing optics or observations."""
    from copy import deepcopy
    from .finite_aperture import _number
    from .film_parallel import _valid_standard
    from .film_surface import setting
    packet = verify(archive,expected_prediction)
    schedule = packet["schedule"]
    if ("parallel" not in schedule or packet["design"].get("reserved")
            or not source.strip() or not permission.strip()):
        raise ValueError("require uncommitted parallel plan and amendment provenance")
    if (not _number(now_s) or not schedule["start_s"]<=now_s<=schedule["deadline_s"]
            or not isinstance(times_s,dict) or not times_s or not times_s.keys()<=set(packet["available"])):
        raise ValueError("register available quotes and monotone amendment time")
    plan = packet["design"]
    if (any(a<now_s for a,b in plan["slots_s"].values())
            or any(c["slot_s"][0]<now_s for c in plan.get("switches",[]))):
        raise ValueError("started batch must resolve through receipts or misses")
    study = deepcopy(packet["study"])
    quotes = _quotes(study)
    previous = {}
    for key,t in times_s.items():
        _,q = quotes[key]
        previous[key] = q["time_s"]
        d = q["duration_s"]
        if (not _number(t) or previous[key]-d<now_s or not now_s<=t-d<t<=schedule["deadline_s"]):
            raise ValueError("only move future slots to a resolved future window")
        q["time_s"] = t
        if not _valid_standard(schedule,q):
            raise ValueError("amended standard outside certificate")
        if q["channel"] in ("R","T"):
            setting(packet["boxes"][0]["gain"],q)
    history = packet["history"]+[dict(parent=expected_prediction,design=packet["design"],
        source=source,permission=permission,rebook=dict(previous_s=previous,times_s=dict(times_s),now_s=now_s))]
    return _seal(study,deepcopy(packet["boxes"]),history,packet["remaining"],
                 dict(schedule,start_s=now_s),{k:quotes[k] for k in packet["available"]},
                 training_audit=packet.get("training_audit"))


def check(*,archive,expected_prediction,blind_csv,source,permission):
    """Blind diagnostics only. Never return fitted boxes for reuse."""
    packet = verify(archive,expected_prediction)
    if packet["design"].get("reserved"):
        raise ValueError("finish outstanding receipts before opening targets")
    if not source.strip() or not permission.strip():
        raise ValueError("identify target provenance")
    held = raw._specs(packet["study"]["lots"],"blind")
    if not held:
        raise ValueError("no registered targets")
    audit = raw._read(blind_csv,held)
    results = []
    for b in packet["boxes"]:
        trial = b["gain"]
        scores = {}
        for (lot,k),r in audit.items():
            score = film_map._score(b["forecast"][lot][k],r["limits"])
            scores.setdefault(lot,{})[k] = score
            if score["status"]=="fail":
                trial = None
            elif trial is not None and r["channel"]!="current_A":
                trial = model._fit(trial,b["targets"][lot][k],r)
        results.append(dict(scores=scores,joint="excluded" if trial is None else "not_excluded"))
    return dict(prediction_sha256=expected_prediction,raw=blind_csv,source=source,
                permission=permission,results=results)


def example(job):
    args = job["steps"][1]["arguments"]
    del args["gain"],args["drift"]
    args["instruments"] = {name:dict(range_nm=[500,650],duration_s=60,
        controls=[[[.98,1.02],[.98,1.02]],[[.94,1.06],[.94,1.06]]]) for name in ("blue","red")}
    for name,l in args["lots"].items():
        for r in l["training"]+l["blind"]+l["candidates"]:
            if r["channel"] in ("R","T"):
                r["instrument"] = "blue" if name=="A" else "red"
        scan = l["candidates"][0]
        scan.update(booking=scan["id"])
        l["candidates"].append(dict(scan,id=scan["id"]+"Early",time_s=4))
    return job


def adaptive_example(job):
    """Add a synthetic bounded optical sweep and a relay opportunity."""
    args = job["steps"][1]["arguments"]
    args["schedule"].update(handover_s=.5,relay_s=[4],
                            shifts=[dict(slot_s=[0,55],operators=2,staff=dict(a=[],b=[]))])
    for lot in args["lots"].values():
        scan = lot["candidates"][0]
        scan.update(refine=dict(power_span=.02,max_segments=6))
    return job
