"""Run a coating design and a predeclared, file-level witness/holdout comparison."""
import csv
import json
import sys

from . import session
from .detector_csv import attach
from .spectra import observations, read_spectrum, rectangular_band, sampled_band


def prepare(files):
    """Read whole CSVs. Preserve raw hashes and normalized observations for replay."""
    rows, sources, seen = [], [], set()
    for spec in files:
        reader = dict(spec)
        split = reader.pop("split")
        quantity = reader.pop("quantity")
        band = reader.pop("band", None)
        if "passive_bounds" in reader:
            raise ValueError("standard uncertainties required")
        table = read_spectrum(**reader)
        digest = table["raw_sha256"]
        if digest in seen:
            raise ValueError("duplicate raw spectrum across input files")
        seen.add(digest)
        points = observations(table, split=split, quantity=quantity)
        if band is not None:
            expand = sampled_band if "offsets" in band else rectangular_band
            points = expand(points, **band)
        rows.extend(points)
        sources.append(dict({k: v for k, v in table.items() if k != "rows"},
                            split=split, quantity=quantity, count=len(points)))
    if {r["split"] for r in rows} != {"fit", "holdout"}:
        raise ValueError("supply separate fit and holdout spectra")
    return rows, sources


def run(*, design, receiver, files, site_maps=None, detector_files=None):
    """Export compatible trials and evaluate the unchanged products across all bands."""
    if design.get("task") not in ("design", "refine"):
        raise ValueError("expected design or refine")
    if detector_files is not None:
        receiver = attach(receiver, detector_files)
    calibration = receiver["calibration"]
    if (receiver.get("task", "coating_batch") != "coating_batch" or
            "candidates" in receiver or "observations" in calibration or
            not calibration.get("specimens")):
        raise ValueError("supply receiver with specimen mappings, omit candidates and observations")
    if site_maps is not None:
        ids = ({c["id"] for c in design["candidates"]} if design["task"] == "design"
               else {"selected"})
        if (not isinstance(site_maps, dict) or set(site_maps) != ids or "site_map" in calibration
                or not all(isinstance(m, dict) for m in site_maps.values())):
            raise ValueError("supply one map per original design id, without a shared map")
    rows, sources = prepare(files)
    with session() as solve:
        planned = solve(dict(design, export_cases=True))
        lots = planned["result"]["products"]
        if not lots:
            return dict(status="no_products", sources=sources, design=planned,
                        observations=rows, batch=None, checks=[])
        if site_maps is not None:
            lots = [dict(lot, site_map=site_maps[lot["design_id"]]) for lot in lots]
        batch = solve(dict(receiver, task="coating_batch", candidates=lots,
                           calibration=dict(calibration, observations=rows)))
    checks = []
    for product in batch["result"]["products"]:
        lot = lots[product["index"]]
        grades = dict(design="pass" if lot["meets_limits"] else "fail",
                      fit=product["fit"], holdout=product["holdout"], receiver=product["status"])
        if "site_models" in product:
            local_layers = (layer for item in product["site_models"]
                            for face in ("layers", "back_layers")
                            for layer in item["model"].get(face, []))
            in_bounds = all(layer["bounds_nm"][0] <= layer["thickness_nm"] <= layer["bounds_nm"][1]
                            for layer in local_layers)
            grades["site_bounds"] = "pass" if in_bounds else "fail"
        status = ("fail" if "fail" in grades.values() else
                  "pass" if set(grades.values()) == {"pass"} else "unresolved")
        checks.append(dict(id=lot["id"], grades=grades, status=status))
    outcome = "evaluated" if checks else "process_rejected"
    return dict(status=outcome, sources=sources, design=planned, batch=batch, checks=checks)


if __name__ == "__main__":
    try:
        print(json.dumps(run(**json.load(sys.stdin)), allow_nan=False))
    except (ValueError, TypeError, KeyError, OSError, csv.Error) as exc:
        sys.exit(str(exc))
