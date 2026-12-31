"""Freeze once. Condition registered observations without solving optics again."""
from hashlib import sha256
import json

from . import film_acquisition as raw, film_yield as model, film_map

_SCHEMA = "wafer-campaign/1"
_BATCH = "wafer-campaign/2"


def _digest(packet):
    return sha256(json.dumps(packet,sort_keys=True,allow_nan=False).encode()).hexdigest()


def _quotes(study):
    return {q["id"]:(name,q) for name,lot in study["lots"].items() for q in lot["candidates"]}


def _seal(study,boxes,history,budget,schedule,quotes,pending=()):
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
    packet = dict(schema=_BATCH if parallel else _SCHEMA,study=study,boxes=boxes,history=history,design=design,
                  remaining=budget,schedule=schedule,available=sorted(quotes),bounds=bounds,
                  status="outer_cover" if boxes else "inconsistent_training")
    return dict(packet=packet,prediction_sha256=_digest(packet))


def freeze(study,boxes):
    quotes = _quotes(study)
    for _,q in quotes.values():
        if "booking" in q and not q["booking"].strip():
            raise ValueError("identify mutually exclusive slots")
    return _seal(study,boxes,[],study["budget"],study["schedule"],quotes)


def verify(archive,expected_prediction):
    packet = archive["packet"]
    schema = _BATCH if "parallel" in packet["schedule"] else _SCHEMA
    if (packet["schema"]!=schema or expected_prediction!=archive["prediction_sha256"]
            or expected_prediction!=_digest(packet) or not packet["boxes"]):
        raise ValueError("expected a feasible unchanged frozen prediction")
    return packet


def update(*,archive,expected_prediction,receipt_csv,source,permission):
    """Condition one purchase or a nonempty subset of a reserved batch."""
    packet = verify(archive,expected_prediction)
    study,design = packet["study"],packet["design"]
    key = design["selected"]
    if not key or not source.strip() or not permission.strip():
        raise ValueError("need selected purchase and provenance")
    all_quotes = _quotes(study)
    if packet["schema"]==_BATCH:
        return _receive(packet,expected_prediction,receipt_csv,source,permission,all_quotes)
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


def _receive(packet,digest,text,source,permission,quotes):
    design = packet["design"]
    selected = design["selected"]
    available = set(packet["available"])
    budget,schedule = packet["remaining"],packet["schedule"]
    if not design.get("reserved"):
        # Commit the entire reservation before looking at any received value.
        budget -= design["cost"]
        schedule = dict(schedule,start_s=design["end_s"])
        bookings = {quotes[k][1]["booking"] for k in selected if "booking" in quotes[k][1]}
        available = {k for k in available if k not in selected and
                     quotes[k][1].get("booking") not in bookings}
    allowed = {(quotes[k][0],k):quotes[k][1] for k in selected}
    names = {(lot,k) for lot,k,*_ in raw._rows(text,raw._READINGS)}
    if not names or not names<=allowed.keys():
        raise ValueError("only outstanding batch readings are accepted")
    received = raw._read(text,{k:allowed[k] for k in names})
    boxes = []
    for b in packet["boxes"]:
        gain = b["gain"]
        for lot,k in sorted(received):
            gain = model._fit(gain,b["unscaled"][k],received[lot,k])
            if gain is None:
                break
        else:
            boxes.append(dict(b,gain=gain))
    pending = [k for k in selected if (quotes[k][0],k) not in received]
    history = packet["history"]+[dict(parent=digest,design=design,source=source,permission=permission,
        raw=text,pending=pending,overrun=[k for (_,k),r in received.items()
            if (r["limits"][1]-r["limits"][0])/2>r["halfwidth"]])]
    return _seal(packet["study"],boxes,history,budget,schedule,
                 {k:quotes[k] for k in available},pending)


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
