"""Screen a finite part roster under one predeclared coating protocol."""
import json
import sys

from .lot_gain import assess
from .coating_record import solve as qualify


def _named(x):
    return isinstance(x, str) and x.strip()


def solve(*, source, kind, roster, min_pass, protocol, records, required_holdouts=None,
          shared_gain=None):
    """Count parts once across all retained explanations and missing records."""
    if not _named(source) or kind not in ("synthetic", "measured"):
        raise ValueError("identify lot source and observation kind")
    if (not isinstance(roster, list) or not roster or not all(map(_named, roster))
            or len(set(roster)) != len(roster) or type(min_pass) is not int
            or not 1 <= min_pass <= len(roster)):
        raise ValueError("supply distinct unit ids and a positive in-range min_pass")
    if not isinstance(records, dict) or not records.keys() <= set(roster):
        raise ValueError("records must be keyed by roster ids")
    receiver = protocol["receiver"]
    if any("holdout" in b.get("detector", {}) for b in receiver["bands"]):
        raise ValueError("receiver exposure holdouts belong to individual units")
    bands = {b["id"] for b in receiver["bands"] if "detector" in b or
             b["id"] in protocol.get("detector_files", {})}
    required = [] if required_holdouts is None else required_holdouts
    if (not isinstance(required, list) or not all(map(_named, required))
            or len(set(required)) != len(required) or not set(required) <= bands):
        raise ValueError("required_holdouts must name distinct detector bands")
    product = {s["id"] for s in receiver["calibration"]["specimens"] if s.get("use_product")}
    shared = protocol.get("files", [])
    if any(f["split"] != "fit" or f["specimen"] in product or f["kind"] != kind for f in shared):
        raise ValueError("shared files must be fit-only witnesses of the declared kind")

    units, sources = [], {}
    for name in roster:
        if name not in records:
            units.append(dict(id=name, status="unresolved", reason="missing_record"))
            continue
        record = records[name]
        if not isinstance(record, dict) or record.keys() - {"files", "site_maps", "holdouts"}:
            raise ValueError("units may supply spectra, site maps and receiver holdouts only")
        files = record["files"]
        if (not any(f["split"] == "holdout" and f["specimen"] in product for f in files)
                or any(f["kind"] != kind for f in files)):
            raise ValueError("require independent finished-part holdout and consistent observation kind")
        held = record.get("holdouts", {})
        if not isinstance(held, dict) or not held.keys() <= bands or any(h["kind"] != kind for h in held.values()):
            raise ValueError("supply matching receiver holdouts for known detectors")
        missing = [key for key in required if key not in held]
        settings = [dict(b, detector=dict(b.get("detector", {}), holdout=held[b["id"]]))
                    if b["id"] in held else b for b in receiver["bands"]]
        job = dict(protocol, files=shared+files, receiver=dict(receiver, bands=settings))
        if "site_maps" in record:
            if "site_maps" in protocol:
                raise ValueError("choose common or per-unit site maps")
            job["site_maps"] = record["site_maps"]
        report = qualify(**job)
        grades = [c["status"] for c in report["checks"]]
        status = "unresolved"
        if grades and all(g == "pass" for g in grades):
            status = "pass"
        elif grades and all(g == "fail" for g in grades):
            status = "fail"
        reason = report["status"] if not grades else "candidate_grades"
        unit = dict(id=name, status=status, reason=reason, report=report)
        if missing:
            unit["missing_holdouts"] = missing
            if status == "pass":
                unit.update(status="unresolved", reason="missing_detector_holdout")
        units.append(unit)
        for item in report["sources"][len(shared):]:
            sources.setdefault(item["raw_sha256"], []).append(unit)

    nominal = _count(source, kind, min_pass, units, sources)
    return nominal if shared_gain is None else assess(nominal, protocol, shared_gain)


def _count(source, kind, min_pass, units, sources):
    duplicates = []
    for digest, group in sources.items():
        if len(group) > 1:
            duplicates.append(dict(raw_sha256=digest, units=[u["id"] for u in group]))
            for unit in group:
                unit.update(status="unresolved", reason="repeated_unit_spectrum")
    low = sum(u["status"] == "pass" for u in units)
    high = len(units)-sum(u["status"] == "fail" for u in units)
    status = "pass" if low >= min_pass else "fail" if high < min_pass else "unresolved"
    return dict(source=source, kind=kind, status=status, min_pass=min_pass,
                pass_count=[low, high], duplicates=duplicates, units=units)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
