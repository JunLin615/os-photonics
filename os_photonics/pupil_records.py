"""Offline intake for joint main and guard counts with separate blocked exposures."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

from .analyzer_records import _json, _named
from .pupil_joint import compare, solve
from .pupil_marker import solve as marker_solve


_COLUMNS = "id,acquisition,instrument,setting,clock,blocked,T,C,start_T_ns,start_C_ns,duration_T_ns,duration_C_ns,sat_T,sat_C"
_ROLES = ("spectrometer","guard")


def _schedule(plan, calibration):
    """Expand each planned pair to one open and one blocked exposure."""
    if plan.get("kind") not in ("measured","synthetic") or not all(
            _named(plan.get(key)) for key in ("source","illumination","clock","basis")):
        raise ValueError("declare kind, source, illumination, clock and basis")
    if not all(_named(calibration.get(k)) for k in ("source","budget_source","basis")):
        raise ValueError("identify calibration and response uncertainty")
    groups = calibration["acquisitions"]
    if not isinstance(groups,list) or not groups or not all(map(_named,groups)):
        raise ValueError("identify independent calibration acquisitions")
    roles = plan["pairs"].keys()
    if (set(roles) not in (set(_ROLES),set(_ROLES)|{"pilot"},set(_ROLES)|{"pilot","marker"})
            or set(calibration["instruments"])!=set(roles)):
        raise ValueError("plan a spectrometer and a guard")
    schedule = {}
    instruments = set()
    for role in roles:
        instrument = calibration["instruments"][role]
        name = instrument["name"]
        if not _named(name) or name in instruments:
            raise ValueError("require distinct instrument names")
        instruments.add(name)
        if any(type(v) is not int or v<1 for v in (instrument["clip_T"],instrument["clip_C"])):
            raise ValueError("specify first invalid high codes")
        rows = plan["pairs"][role]
        if role=="pilot":
            if not rows or any(r["split"]!="fit" for r in rows):
                raise ValueError("use all planned pilot rows for mask inference")
        elif not 2<=len(rows)<=32 or {r["split"] for r in rows}!={"fit","holdout"}:
            raise ValueError("assign fit and held pairs per instrument")
        for row in rows:
            if not _named(row["setting"]) or row["setting"] not in instrument["settings"]:
                raise ValueError("unknown planned setting")
            for field in ("duration_ns","dark_multiple"):
                if type(row[field]) is not int or row[field]<1:
                    raise ValueError("positive integer exposure and dark multiple required")
            for blocked,key in enumerate((row["id"],row["dark_id"])):
                if not _named(key) or key in schedule:
                    raise ValueError("require globally unique science and blocked IDs")
                duration = row["duration_ns"]*(row["dark_multiple"] if blocked else 1)
                schedule[key] = (role,row,blocked,duration)
    return schedule


def audit(plan_path, calibration_path, counts_path):
    """Retain records and provenance, compare only when all planned pairs are usable."""
    data = [Path(p).read_bytes() for p in (plan_path,calibration_path,counts_path)]
    plan,cal = map(_json,data[:2])
    schedule = _schedule(plan,cal)
    optical = "pilot" in plan["pairs"]
    marker = "marker" in plan["pairs"]
    hashes = dict(zip(("plan","calibration","counts"),[sha256(x).hexdigest() for x in data]))
    issues,records = [],[]
    report = dict(status="unresolved",issues=issues,records=records,plan=plan,
                  calibration=cal,sha256=hashes,result=None)

    def flag(code,*lines):
        issues.append(dict(code=code,lines=list(lines)))

    if plan.get("calibration_sha256")!=hashes["calibration"]:
        flag("calibration_digest")
    for key in ("kind","basis"):
        if plan[key]!=cal.get(key):
            flag("calibration_"+key)
    for key in ("same_distribution","independent_poisson","stable_dark","common_clock"):
        if plan.get(key) is not True:
            flag(key)
    if optical:
        for key in ("common_geometry","shared_ratio","linear_poisson"):
            if plan.get(key) is not True:
                flag(key)
    if marker:
        for key in ("stationary_line","independent_marker"):
            if plan.get(key) is not True:
                flag(key)
        if not _named(cal.get("transfer_source")):
            flag("transfer_source")
    table = csv.DictReader(io.StringIO(data[2].decode("utf-8-sig"),newline=""),strict=True)
    if sorted(table.fieldnames or [])!=sorted(_COLUMNS.split(",")):
        raise ValueError("unexpected or duplicate capture columns")
    by_id,groups,windows = {},{},[]
    for row in table:
        line = table.line_num
        if None in row or None in row.values():
            raise ValueError(f"ragged CSV ending at line {line}")
        key = row["id"]
        entry = dict(line=line,raw=row)
        records.append(entry)
        if key not in schedule:
            flag("unplanned",line)
            continue
        if key in by_id:
            flag("duplicate",by_id[key]["line"],line)
        by_id[key] = entry
        role,pair,blocked,duration = schedule[key]
        instrument = cal["instruments"][role]
        entry.update(role=role,split=pair["split"])
        group = row["acquisition"]
        if not _named(group) or group in cal["acquisitions"]:
            flag("invalid_acquisition",line)
        previous,origin = groups.setdefault(group,(pair["split"],line))
        if previous!=pair["split"]:
            flag("split_leakage",origin,line)
        if row["setting"]!=pair["setting"] or row["instrument"]!=instrument["name"]:
            flag("setting",line)
        if row["clock"]!=plan["clock"]:
            flag("clock",line)
        if row["blocked"]!=("true" if blocked else "false"):
            flag("blocked",line)

        def integer(field):
            value = row[field]
            if not value.isascii() or not value.isdigit() or len(value)>24:
                flag("invalid_"+field,line)
                return None
            return int(value)

        starts = []
        for port in "TC":
            count = integer(port)
            if count is not None and (count>=instrument["clip_"+port] or count>10**12):
                flag("clip_"+port,line)
            entry[port] = count
            if row["sat_"+port]!="false":
                flag("saturation_"+port,line)
            if integer("duration_"+port+"_ns")!=duration:
                flag("duration_"+port,line)
            starts.append(integer("start_"+port+"_ns"))
        if starts[0]!=starts[1]:
            flag("unsynchronized",line)
        if starts[0] is not None:
            windows.append((role,starts[0],starts[0]+duration,line))
    report["missing_ids"] = sorted(set(schedule)-set(by_id))
    if report["missing_ids"]:
        flag("missing")
    windows.sort()
    for (role,_,end,line),(other,start,_,next_line) in zip(windows,windows[1:]):
        if role==other and start<end:
            flag("overlap",line,next_line)
    if issues:
        return report

    request = dict(guard_risk=plan["guard_risk"],same_distribution=True)
    if optical:
        if "main_risk" in plan:
            raise ValueError("provide alpha instead of main_risk for the pilot path")
        model = cal["optics"]
        supported = {"design","assessment","bands_nm","band_panels","segments",
                     "calibration_grid","center_nm","scale_range","subtiles"}
        if set(model)-supported:
            raise ValueError("unsupported optical inputs")
        request.update(model,alpha=plan["alpha"],common_geometry=True)
    else:
        request["main_risk"] = plan["main_risk"]
    if marker:
        request.update(independent_marker=True,marker_minus_center_nm=cal["marker_minus_center_nm"])
    for role in plan["pairs"]:
        instrument = cal["instruments"][role]
        frames = []
        for row in plan["pairs"][role]:
            on,off = by_id[row["id"]],by_id[row["dark_id"]]
            setting = instrument["settings"][row["setting"]]
            if set(setting)&{"id","dark","split","T","C"}:
                raise ValueError("calibration cannot supply counts or assignments")
            if role=="pilot":
                if set(setting)!={"pattern"}:
                    raise ValueError("map pilot settings to recipe patterns")
                frames.append(dict(id=row["id"],pattern=setting["pattern"],
                    count=on["T"],reference_count=on["C"],stable_background=True,
                    signal_dark=dict(count=off["T"],duration_ratio=row["dark_multiple"]),
                    reference_dark=dict(count=off["C"],duration_ratio=row["dark_multiple"])))
                continue
            dark = dict(id=row["dark_id"],T=off["T"],C=off["C"],duration_ratio=row["dark_multiple"])
            frames.append(dict(setting,id=row["id"],T=on["T"],C=on["C"],dark=dark,split=row["split"]))
        if role=="pilot":
            request["observation"] = dict(source=plan["source"],kind=plan["kind"],frames=frames,
                linear_poisson=True,simultaneous=True,unsaturated=True,shared_ratio=True,
                unit_ratio=instrument["unit_ratio"],panels=instrument.get("panels",1))
            continue
        common = dict(source=plan["source"],kind=plan["kind"],simultaneous=True,
                      independent_poisson=True,unsaturated=True,frames=frames)
        if role=="marker":
            if not _named(instrument.get("source")):
                raise ValueError("identify the marker source")
            common.update(source=instrument["source"],marker_nm=instrument["marker_nm"],
                          risk=plan["marker_risk"],stationary_line=True,stable_dark=True)
            for key in ("profile","mixture"):
                if key in instrument:
                    common[key] = instrument[key]
        elif role=="guard":
            common.update(fixed_distribution=True,bands=instrument["bands"])
        else:
            common.update(fixed_shape=True,offsets_nm=instrument["offsets_nm"],mixture_axes=instrument["mixture_axes"])
            key = "source_interval_nm" if marker else "photon_anchor_nm"
            if ("source_interval_nm" in instrument)==("photon_anchor_nm" in instrument) or key not in instrument:
                raise ValueError("use an absolute center interval with marker, fixed anchor otherwise")
            common[key] = instrument[key]
        request[role] = common
    for key in ("alignment","visibility","drift","moments"):
        if key in cal:
            request[key] = cal[key]
    entry = "marker_solve" if marker else "solve" if optical else "compare"
    run = marker_solve if marker else solve if optical else compare
    result = run(**request)
    return dict(report,entry=entry,request=request,result=result,status=result["status"])


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("plan_path","calibration_path","counts_path"):
        parser.add_argument(name)
    print(json.dumps(audit(**vars(parser.parse_args())),allow_nan=False))
