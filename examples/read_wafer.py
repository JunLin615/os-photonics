"""Independent marginal check of a registered forecast. Standard library only."""
import csv
import hashlib
import itertools
import json
import math
import sys


def interval(row):
    lot,key,channel,*data = row
    if channel in ("current_A","thickness_nm"):
        if any(data[2:]):
            raise ValueError("unexpected count data")
        data = data[:2]
    edges = []
    for value,err in zip(data[::2],data[1::2]):
        x,d = float(value),float(err)
        if d<0 or not all(map(math.isfinite,(x-d,x+d))):
            raise ValueError("invalid interval")
        edges.append((x-d,x+d))
    if len(edges)==1:
        return edges[0]
    if edges[1][0]<=edges[2][1]:
        raise ValueError("dark overlaps reference")
    corners = [(v-d)/(r-d) for v,r,d in itertools.product(*edges)]
    if not all(map(math.isfinite,corners)):
        raise ValueError("nonfinite count ratio")
    return min(corners),max(corners)


def remaining(packet):
    """Independently sum committed quote and selector charges, then missed-slot credits."""
    study = packet["study"]
    quotes = {r["id"]:r for lot in study["lots"].values() for r in lot["candidates"]}
    stations = study["schedule"].get("stations",{})

    def charge(plan):
        total = sum(quotes[k]["cost"] for k in plan["selected"])
        total += sum(stations[c["station"]]["switch_cost"] for c in plan.get("switches",[]))
        if total!=plan["cost"]:
            raise ValueError("inconsistent reservation charge")
        return total

    balance = study["budget"]
    for event in packet["history"]:
        if "rebook" in event:
            continue
        design = event["design"]
        if "amend" in event:
            if "revised" not in event:
                return None  # Older amendments did not retain the revised plan.
            if design.get("reserved"):
                balance += charge(event["previous"])
            balance -= charge(event["revised"])
        elif not design.get("reserved"):
            balance -= charge(design)
        for k,value in event.get("refunds",{}).items():
            if k not in design["selected"] or value!=quotes[k].get("refund",0):
                raise ValueError("invalid missed-slot credit")
            balance += value
        if balance<0:
            raise ValueError("budget exceeded")
    if balance!=packet["remaining"]:
        raise ValueError("inconsistent final balance")
    return balance


def main(path,digest,stage,readings):
    with open(path,encoding="utf8") as f:
        raw = json.load(f)
    archive = raw.get("results",raw)
    p = archive["packet"]
    actual = hashlib.sha256(json.dumps(p,sort_keys=True,allow_nan=False).encode()).hexdigest()
    batch = "parallel" in p["schedule"]
    if (p["schema"] not in ("wafer-campaign/6","wafer-campaign/5","wafer-campaign/4","wafer-campaign/3","wafer-campaign/2" if batch else "wafer-campaign/1")
            or actual!=digest or archive["prediction_sha256"]!=digest
            or not p["boxes"]):
        raise ValueError("invalid or infeasible prediction")
    lots = p["study"]["lots"]
    balance = remaining(p) if batch and p["schema"]=="wafer-campaign/6" else None
    if stage=="receipt":
        selected = p["design"]["selected"]
        specs = {(k,r["id"],r["channel"]) for k,l in lots.items() for r in l["candidates"]
                 if r["id"] in (selected if batch else [selected])}
    elif stage=="blind":
        if p["design"].get("reserved"):
            raise ValueError("pending receipts")
        specs = {(k,r["id"],r["channel"]) for k,l in lots.items() for r in l["blind"]}
    else:
        raise ValueError("specify blind or receipt")
    if not specs:
        raise ValueError("no registered rows")
    observed = {}
    with open(readings,encoding="utf8",newline="") as f:
        rows = csv.reader(f,strict=True)
        if next(rows)!=("lot,id,channel,value,error,reference,reference_error,dark,dark_error").split(","):
            raise ValueError("wrong header")
        for row in rows:
            if len(row)!=9 or any(x.strip()!=x for x in row):
                raise ValueError("malformed row")
            lot,key,ch = row[:3]
            specs.remove((lot,key,ch))
            observed[lot,key] = interval(row)
    if not observed or (specs and (stage=="blind" or not batch)):
        raise ValueError("missing observations")
    keep = []
    for i,b in enumerate(p["boxes"]):
        for (lot,key),(lo,hi) in observed.items():
            if stage=="receipt":
                a,z = b["offers"][key] if batch else b["offer"]
            else:
                a,z = b["forecast"][lot][key]
            if a>hi or z<lo:
                break
        else:
            keep.append(i)
    states = [p["boxes"][i]["decisions"] for i in keep]
    counts = None if not keep else [min(s.count("pass") for s in states),
        max(len(s)-s.count("fail") for s in states)+p["study"]["missing"]]
    report = dict(marginal_overlap=keep,receipt_count_cover=counts if stage=="receipt" else None)
    if p["schema"]=="wafer-campaign/6":
        report["verified_remaining"] = balance
    print(json.dumps(report))


if __name__=="__main__":
    main(*sys.argv[1:])
