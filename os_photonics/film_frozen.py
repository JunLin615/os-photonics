"""Freeze once. Condition registered observations without solving optics again."""
from hashlib import sha256
import json

from . import film_acquisition as raw, film_yield as model, film_map

_SCHEMA = "wafer-campaign/1"


def _digest(packet):
    return sha256(json.dumps(packet,sort_keys=True,allow_nan=False).encode()).hexdigest()


def _quotes(study):
    return {q["id"]:(name,q) for name,lot in study["lots"].items() for q in lot["candidates"]}


def _seal(study,boxes,history,budget,schedule,quotes):
    held = raw._specs(study["lots"],"blind")
    for b in boxes:
        b["forecast"] = {}
        for (lot,key),r in held.items():
            b["forecast"].setdefault(lot,{})[key] = model._scale(r,b["targets"][lot][key],b["gain"])
    bounds = design = None
    if boxes:
        bounds = model._summary(boxes,study["units"],study["missing"])
        design = model._choose(boxes,study["units"],quotes,budget,study["horizon"],
                               True,study["reading_cells"],schedule)
    if design and design["selected"]:
        key = design["selected"]
        for b in boxes:
            b["offer"] = model._scale(quotes[key][1],b["unscaled"][key],b["gain"])
    else:
        for b in boxes:
            b.pop("offer",None)
    packet = dict(schema=_SCHEMA,study=study,boxes=boxes,history=history,design=design,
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
    if (packet["schema"]!=_SCHEMA or expected_prediction!=archive["prediction_sha256"]
            or expected_prediction!=_digest(packet) or not packet["boxes"]):
        raise ValueError("expected a feasible unchanged frozen prediction")
    return packet


def update(*,archive,expected_prediction,receipt_csv,source,permission):
    """Accept one registered purchase. Return a new immutable forecast."""
    packet = verify(archive,expected_prediction)
    study,design = packet["study"],packet["design"]
    key = design["selected"]
    if not key or not source.strip() or not permission.strip():
        raise ValueError("need selected purchase and provenance")
    all_quotes = _quotes(study)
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


def check(*,archive,expected_prediction,blind_csv,source,permission):
    """Blind diagnostics only. Never return fitted boxes for reuse."""
    packet = verify(archive,expected_prediction)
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
