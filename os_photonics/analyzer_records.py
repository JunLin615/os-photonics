"""Offline audit and reduction of complementary analyzer acquisition records."""
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import io
import json
from pathlib import Path

from .analyzer_state import _axis, compare
from .analyzer_counts import _interval


_COLUMNS = "id,acquisition,trigger_ns,instrument,wavelength_nm,exposure_us,setting,T,C,sat_T,sat_C,synchronous"


def _named(value):
    return isinstance(value,str) and value and value.strip()==value


def _unique(items):
    result = {}
    for key,value in items:
        if key in result:
            raise ValueError("duplicate JSON key "+key)
        result[key] = value
    return result


def _json(raw):
    value = json.loads(raw.decode("utf-8-sig"),object_pairs_hook=_unique)
    if not isinstance(value,dict):
        raise ValueError("expected a JSON object")
    json.dumps(value,allow_nan=False)
    return value


def _validate_metadata(plan,cal):
    for obj in (plan,cal):
        if (not all(_named(obj.get(k)) for k in ("source","instrument","basis")) or
                obj.get("kind") not in ("synthetic","measured") or
                type(obj.get("exposure_us")) is not int or obj["exposure_us"]<=0 or
                _interval([obj["wavelength_nm"]]*2)[0]<=0):
            raise ValueError("identify source, kind, instrument, basis, wavelength and exposure")
    if not all(_named(plan.get(k)) for k in ("specimen","incident_side","illumination","clock")):
        raise ValueError("identify specimen, incident side, illumination and trigger clock")
    assignments = plan["records"]
    if (not isinstance(assignments,dict) or not all(_named(k) for k in assignments) or
            {v["split"] for v in assignments.values()}!={"fit","holdout","dark"} or
            sum(v["split"]!="dark" for v in assignments.values())>8 or
            any(not _named(v["setting"]) or (v["setting"]=="dark")!=(v["split"]=="dark")
                for v in assignments.values())):
        raise ValueError("plan dark records and up to eight fit/holdout settings")
    groups = cal["acquisitions"]
    if (not isinstance(groups,list) or not groups or not all(map(_named,groups)) or
            len(set(groups))!=len(groups) or not _named(cal.get("budget_source"))):
        raise ValueError("identify calibration acquisitions and uncertainty source")
    if not isinstance(cal["settings"],dict) or "dark" in cal["settings"]:
        raise ValueError("expected analyzer setting map")
    for vector in cal["settings"].values():
        _axis(vector)
    for c in ("T","C"):
        if (_interval(cal["full_"+c])[0]<=0 or
                type(cal["radius_"+c]) is not int or cal["radius_"+c]<0 or
                type(cal["clip_"+c]) is not int or cal["clip_"+c]<=0):
            raise ValueError("invalid full signal, count radius or clip threshold")


def audit(plan_path,calibration_path,counts_path):
    """Retain every input row. Any blocking defect prevents a comparison."""
    data = [Path(path).read_bytes() for path in (plan_path,calibration_path,counts_path)]
    plan,cal = map(_json,data[:2])
    _validate_metadata(plan,cal)
    hashes = dict(zip(("plan","calibration","counts"),[sha256(b).hexdigest() for b in data]))
    issues,records = [],[]
    report = dict(status="unresolved",sha256=hashes,plan=plan,calibration=cal,
                  records=records,issues=issues,result=None)

    def flag(code,*lines):
        issues.append(dict(code=code,lines=list(lines)))

    if plan.get("calibration_sha256")!=hashes["calibration"]:
        flag("calibration_digest")
    for key in ("instrument","basis","exposure_us","wavelength_nm","kind"):
        if plan[key]!=cal[key]:
            flag("calibration_"+key)
    if plan.get("stationary") is not True:
        flag("stationarity_unknown")
    table = csv.DictReader(io.StringIO(data[2].decode("utf-8-sig"),newline=""),strict=True)
    if sorted(table.fieldnames or [])!=sorted(_COLUMNS.split(",")):
        raise ValueError("unexpected or duplicate acquisition columns")
    seen,groups,triggers = {},{},{}
    dark,science = [],[]
    for row in table:
        line = table.line_num
        if None in row or None in row.values():
            raise ValueError(f"ragged CSV record ending at {line}")
        key,group = row["id"],row["acquisition"]
        assignment = plan["records"].get(key,{})
        split = assignment.get("split")
        entry = dict(line=line,raw=row,split=split)
        records.append(entry)
        if not split:
            flag("unplanned_record",line)
        if key in seen:
            flag("duplicate_id",seen[key],line)
        seen[key] = line
        if not _named(group):
            flag("unknown_acquisition",line)
        if group in cal["acquisitions"]:
            flag("calibration_reuse",line)
        previous,origin = groups.setdefault(group,(split,line))
        if previous!=split:
            flag("acquisition_leakage",origin,line)
        if row["instrument"]!=plan["instrument"]:
            flag("instrument",line)
        if row["synchronous"]!="true":
            flag("unsynchronized",line)
        setting = row["setting"]
        if setting!=assignment.get("setting") or (split!="dark" and setting not in cal["settings"]):
            flag("setting",line)
        try:
            wavelength = Decimal(row["wavelength_nm"])
        except InvalidOperation:
            wavelength = Decimal("NaN")
        if not wavelength.is_finite() or wavelength!=Decimal(str(plan["wavelength_nm"])):
            flag("wavelength",line)

        def integer(name):
            token = row[name]
            if not token.isascii() or not token.isdigit() or len(token)>24:
                flag("invalid_"+name,line)
                return None
            return int(token)

        if integer("exposure_us")!=plan["exposure_us"]:
            flag("exposure",line)
        trigger = integer("trigger_ns")
        if trigger is not None:
            if trigger in triggers:
                flag("reused_trigger",triggers[trigger],line)
            triggers[trigger] = line
        for c in ("T","C"):
            if row["sat_"+c]!="false":
                flag(("saturated_" if row["sat_"+c]=="true" else "unknown_saturation_")+c,line)
            n = integer(c)
            if n is not None:
                if n>=cal["clip_"+c]:
                    flag("clip_"+c,line)
                radius = cal["radius_"+c]
                entry[c] = [n-radius,n+radius]
        (dark if split=="dark" else science).append(entry)
    report["missing_ids"] = sorted(set(plan["records"])-set(seen))
    if report["missing_ids"]:
        flag("missing_records")
    # One non-overlapping two-channel exposure per trigger on the same clock.
    stamps = sorted(triggers)
    for t,u in zip(stamps,stamps[1:]):
        if u-t<1000*plan["exposure_us"]:
            flag("overlapping_exposures",triggers[t],triggers[u])
    # Equal digitized pairs can also be genuine replicates. Surface them
    # without claiming a second exposure occurred or excluding it.
    report["matching_readouts"] = [
        [x["line"],y["line"]] for x in science if x["split"]=="fit"
        for y in science if y["split"]=="holdout" and
        x["raw"]["setting"]==y["raw"]["setting"] and
        all(c in x and x[c]==y.get(c) for c in ("T","C"))]
    if issues:
        return report

    request = dict(source=plan["source"],full_T=cal["full_T"],full_C=cal["full_C"],readings=[])
    for c in ("T","C"):
        low,high = max(x[c][0] for x in dark),min(x[c][1] for x in dark)
        request["dark_"+c] = [low,high]
        if low>high:
            flag("inconsistent_dark_"+c,*(x["line"] for x in dark))
    report["dark_intersection"] = {c:request["dark_"+c] for c in ("T","C")}
    if issues:
        return dict(report,status="dark_mismatch")
    for entry in science:
        entry["index"] = len(request["readings"])
        request["readings"].append(dict(split=entry["split"],saturated=False,
            analyzer_quv=cal["settings"][entry["raw"]["setting"]],T=entry["T"],C=entry["C"]))
    result = compare(**request)
    return dict(report,status=result["status"],request=request,result=result)


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("plan_path","calibration_path","counts_path"):
        parser.add_argument(name)
    print(json.dumps(audit(**vars(parser.parse_args())),allow_nan=False))
