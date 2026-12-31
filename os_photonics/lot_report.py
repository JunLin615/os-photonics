"""Read a trusted saved coating_manifest study without rerunning the solver."""
import argparse
import csv
import io
import json
import sys


def rows(saved, *, view="units"):
    """Emit one row per declared unit or retained candidate and detector band."""
    if (saved.get("schema") != "os-photonics/study/1" or
            saved["input"].get("utility") != "coating_manifest" or
            view not in ("units", "currents")):
        raise ValueError("expected a coating_manifest study and units or currents")
    args, result = saved["input"]["arguments"], saved["result"]
    if "materials" in result:
        grades = {u["id"]: u["status"] for u in result["units"]}
        for material, report in result["materials"].items():
            digest = report["acquisitions"]["deposition"]["constants_sha256"]
            for row in rows(dict(saved, result=report), view=view):
                yield dict(material=material, constants_sha256=digest, overall_lot_status=result["status"],
                           overall_low=result["pass_count"][0], overall_high=result["pass_count"][1],
                           overall_status=grades[row["unit"]], **row)
        return
    if "shapes" in result:
        grades = {u["id"]: u["status"] for u in result["units"]}
        for shape, report in result["shapes"].items():
            for row in rows(dict(saved, result=report), view=view):
                yield dict(**({"continuous": result["continuous"]} if "continuous" in result else {}),
                           shape=shape, combined_lot_status=result["status"],
                           combined_low=result["pass_count"][0], combined_high=result["pass_count"][1],
                           combined_status=grades[row["unit"]], **row)
        return
    nominal = result.get("nominal", result)
    raw = result["acquisitions"]
    observed = {(item["unit"], item["band"]) for item in raw["exposures"]}
    transfer = result.get("transfer", {}).get("status")
    gain = result.get("shared_gain", {}).get("interval", [1, 1] if not transfer else [None, None])
    base = dict(source=result["source"], kind=result["kind"], manifest_sha256=raw["manifest_sha256"],
                lot_status=result["status"], min_pass=result["min_pass"],
                pass_low=result["pass_count"][0], pass_high=result["pass_count"][1],
                transfer=transfer, gain_low=gain[0], gain_high=gain[1])
    drift = raw.get("deposition", {})
    has_drift = ("drift" in (args.get("deposition") or {}) or
                 any("drift" in t for t in (args.get("material_tables") or {}).values()))
    for unit, ref in zip(result["units"], nominal["units"]):
        name = unit["id"]
        entry = dict(base, unit=name, status=unit["status"], nominal_status=ref["status"],
                     nominal_reason=ref["reason"])
        if has_drift:
            entry.update(drift_sha256=drift.get("drift_sha256"), drift_source=drift.get("drift_source"),
                         drift_nm=drift.get("drift_nm", {}).get(name))
        report = ref.get("report", {})
        if view == "units":
            missing = [b for b in args.get("required_holdouts") or [] if (name, b) not in observed]
            yield dict(entry, pending_spectra=raw["pending"].get(name, []),
                       pending_thickness=name in raw.get("deposition", {}).get("pending", []),
                       pending_exposures=missing, candidates=len(report.get("checks", [])),
                       guaranteed=unit.get("guaranteed"), possible=unit.get("possible"))
            continue
        if not report.get("checks"):
            continue
        for product in report["batch"]["result"]["products"]:
            for band in product["bands"]:
                meter = band.get("detector")
                if meter is None:
                    continue
                lo, hi = meter["current_A"]
                dark = meter.get("dark_A", 0)
                held = meter.get("holdout", {})
                yield dict(entry, product=product["id"], band=band["id"],
                           calibration=meter["source"], missing_W=meter["missing_W"],
                           predicted_low_A=None if gain[0] is None else dark+lo*gain[0],
                           predicted_high_A=None if hi is None or gain[1] is None else dark+hi*gain[1],
                           dark_A=dark, saturation_A=meter.get("saturation_A"),
                           observation=held.get("source"), observed_A=held.get("raw_A"),
                           saturated=held.get("saturated", False) if held else None,
                           tolerance_A=held.get("tolerance_A"),
                           nominal_agreement=held.get("agreement"))


def export_csv(saved, *, view="units"):
    """Return machine-readable CSV, with lists and objects encoded as JSON."""
    output = io.StringIO(newline="")
    writer = None
    for row in rows(saved, view=view):
        if writer is None:
            writer = csv.DictWriter(output, fieldnames=list(row))
            writer.writeheader()
        writer.writerow({k: json.dumps(v, ensure_ascii=False, allow_nan=False)
                         if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})
    return output.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--view", choices=("units", "currents"), default="units")
    opts = parser.parse_args()
    sys.stdout.buffer.write(export_csv(json.load(sys.stdin), view=opts.view).encode("utf-8"))
