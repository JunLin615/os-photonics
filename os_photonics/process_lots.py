"""Transfer material hypotheses to independent deposition lots."""
from copy import deepcopy
import json
import sys

from . import solve as kernel


def _named(value):
    return isinstance(value,str) and value.strip()


def _status(parts):
    return "excluded" if "excluded" in parts else "possible" if "possible" in parts else "feasible"


def solve(*, job, models, lots):
    """Fit fixed material alternatives on whole lots, then check joint held readings."""
    if job.get("task")!="processcover" or "instruments" in job:
        raise ValueError("supply a processcover template with instruments on individual lots")
    readings = set()
    for row in job["rows"]:
        if row["role"]=="target":
            continue
        if row["role"]!="observe" or row.keys() & {"value","abs_error","counts","error_counts","instrument"}:
            raise ValueError("use observation templates without readings")
        readings.add(row["id"])
    if not readings or not models or not lots:
        raise ValueError("supply observations, models and lots")
    for records in (models,lots):
        ids = [r["id"] for r in records]
        if not all(_named(r["source"]) and _named(r["id"]) for r in records) or len(set(ids))!=len(ids):
            raise ValueError("use unique ids and cite sources")
    if {lot["role"] for lot in lots}!={"fit","holdout"}:
        raise ValueError("split whole lots between fit and holdout")
    if any(set(lot["readings"])!=readings for lot in lots):
        raise ValueError("supply one reading per observation on each lot")
    labels = {layer["material_id"] for d in job["stacks"] for face in ("layers","back_layers")
              for layer in d["stack"].get(face,[]) if "material_id" in layer}
    keys = set(models[0]["indices"])
    if not keys or not keys<=labels or not all(map(_named,keys)):
        raise ValueError("name materials present in the stacks")
    cases = []
    for model in models:
        if set(model["indices"])!=keys:
            raise ValueError("override the same materials for all alternatives")
        stacks = deepcopy(job["stacks"])
        for device in stacks:
            for face in ("layers","back_layers"):
                for layer in device["stack"].get(face,[]):
                    label = layer.get("material_id")
                    if label in keys:
                        layer["n"] = model["indices"][label]
        for lot in lots:
            rows = []
            for row in job["rows"]:
                if row["role"]=="target":
                    rows.append(row)
                    continue
                reading = lot["readings"][row["id"]]
                if set(reading) not in ({"value","abs_error"},{"instrument","counts","error_counts"}):
                    raise ValueError("give a power fraction or raw meter reading")
                # Verify the entire lot on the same boxes without fitting it.
                rows.append(dict(row,role="fit" if lot["role"]=="fit" else "verify",**reading))
            cases.append(dict(job,stacks=stacks,rows=rows,instruments=lot.get("instruments",[])))
    results = iter(kernel(cases))
    reports = []
    for model in models:
        training, held = [], []
        for lot in lots:
            r = next(results)["result"]
            entry = dict(id=lot["id"],source=lot["source"],budget=r["budget"])
            if lot["role"]=="fit":
                training.append(dict(entry,fit=r["initial"]))
                continue
            boxes = r["boxes"]
            # These ranges include instrument references, never the held readings.
            blind = {name:[min(b["ranges"][i][0] for b in boxes),
                           max(b["ranges"][i][1] for b in boxes)] if boxes else None
                     for i,name in enumerate(r["row_ids"])}
            held.append(dict(entry,blind_fractions=blind,blind=r["initial"],joint=r["conditioned"]))
        status = _status([item["fit"]["status"] for item in training])
        reports.append(dict(id=model["id"],source=model["source"],training=training,status=status,
                            holdouts=held if status!="excluded" else []))
    retained = [m for m in reports if m["status"]!="excluded"]
    # A single material alternative must transfer across *all* reserve lots.
    joint = [_status([m["status"]]+[h["joint"]["status"] for h in m["holdouts"]]) for m in retained]
    transfer = ("no_training_model" if not joint else "feasible" if "feasible" in joint
                else "possible" if "possible" in joint else "excluded")
    return dict(source=job["source"],kind=job["kind"],models=reports,
                retained=[r["id"] for r in retained],status=transfer)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
