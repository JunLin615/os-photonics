"""Import local film constants and complete thickness maps for one batch."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path


def _table(path, headers):
    raw = path if isinstance(path, bytes) else Path(path).read_bytes()
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    if sorted(rows.fieldnames or []) != sorted(headers):
        raise ValueError(f"expected headers {headers}")
    result = []
    for row in rows:
        if None in row or any(not v or not v.strip() for v in row.values()):
            raise ValueError(f"missing or extra field on line {rows.line_num}")
        result.append({k: v.strip() for k, v in row.items()})
    if not result:
        raise ValueError("empty table")
    return result, hashlib.sha256(raw).hexdigest()


def _number(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError("expected finite values")
    return value


def import_batch(spec, constants_path, thickness_path):
    """Build a tolerance request. Keep raw source files separate."""
    for key in ("source", "batch", "instrument"):
        if not isinstance(spec[key], str) or not spec[key].strip():
            raise ValueError(f"missing {key}")
    if spec["kind"] not in ("synthetic", "measured"):
        raise ValueError("unknown source kind")
    constants, nk_digest = _table(constants_path, ["material_id", "wavelength_nm", "n", "k"])
    thickness, map_digest = _table(thickness_path, [
        "site", "x_mm", "y_mm", "weight", "layer", "material_id", "thickness_nm"])
    spectra = {}
    for row in constants:
        w, n, k = (_number(row[key]) for key in ("wavelength_nm", "n", "k"))
        if w <= 0 or n <= 0 or k < 0:
            raise ValueError("invalid vacuum wavelength or passive index")
        samples = spectra.setdefault(row["material_id"], {})
        if w in samples:
            raise ValueError("repeated material wavelength")
        samples[w] = [w, n, k]
    settings = spec["conditions"]
    if "back_layers" in settings:
        raise ValueError("declare rear deposition in back_layers beside layers, with matching CSV rows")
    if "back_layers" in spec and "substrate_thickness_nm" not in settings:
        raise ValueError("rear deposition requires a finite substrate")
    layers = []
    front = len(spec["layers"])
    for layer in spec["layers"] + spec.get("back_layers", []):
        label = layer["material_id"]
        if label not in spectra or "n" in layer:
            raise ValueError("provide each index only through the material file")
        samples = spectra[label]
        index = dict(source=spec["source"], kind=spec["kind"], batch=spec["batch"],
                     raw_sha256=nk_digest, samples=[samples[w] for w in sorted(samples)])
        layers.append(dict(layer, n=index))
    sites = {}
    for row in thickness:
        i = int(row["layer"])
        if not 0 <= i < len(layers) or layers[i]["material_id"] != row["material_id"]:
            raise ValueError("layer number or material does not match nominal stack")
        x, y, weight, d = (_number(row[k]) for k in ("x_mm", "y_mm", "weight", "thickness_nm"))
        if weight <= 0 or d < 0:
            raise ValueError("invalid site weight or thickness")
        site = sites.setdefault(row["site"], dict(id=row["site"], x_mm=x, y_mm=y,
                                                weight=weight, delta_nm=[None]*len(layers)))
        if (site["x_mm"], site["y_mm"], site["weight"]) != (x, y, weight):
            raise ValueError("conflicting coordinates or weights for site")
        if site["delta_nm"][i] is not None:
            raise ValueError("repeated layer at site")
        site["delta_nm"][i] = d - _number(layers[i]["thickness_nm"])
    if any(None in site["delta_nm"] for site in sites.values()):
        raise ValueError("incomplete thickness map")
    reserved = {"task", "layers", "scenarios", "provenance"}
    if reserved.intersection(settings):
        raise ValueError("conflicting condition fields")
    return dict(settings, task="tolerance", layers=layers[:front],
                **({"back_layers": layers[front:]} if "back_layers" in spec else {}),
                scenarios=[dict(id=spec["batch"], points=list(sites.values()))],
                provenance=dict(source=spec["source"], batch=spec["batch"], kind=spec["kind"],
                                instrument=spec["instrument"], thickness_sha256=map_digest,
                                constants_sha256=nk_digest))


def site_map(batch):
    """Register the offsets of an imported batch in coating_batch.calibration."""
    scenario, = batch["scenarios"]
    if set(scenario) != {"id", "points"} or scenario["id"] != batch["provenance"]["batch"]:
        raise ValueError("use an unmodified deposition scenario")
    layers = batch["layers"] + batch.get("back_layers", [])
    return dict(source=batch["provenance"]["source"], provenance=batch["provenance"],
                material_ids=[layer["material_id"] for layer in layers], points=scenario["points"])


def design_candidate(batch):
    """Recover the reference stack and its own optical constants from import_batch."""
    optical = ("incident_n", "substrate_n", "substrate_thickness_nm", "coherence",
               "alpha_power_m_inv", "exit_n", "layers", "back_layers")
    return dict(id=batch["provenance"]["batch"], stack={k: batch[k] for k in optical if k in batch})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("constants")
    parser.add_argument("thickness")
    args = parser.parse_args()
    try:
        print(json.dumps(import_batch(json.load(sys.stdin), args.constants, args.thickness),
                         allow_nan=False))
    except (ValueError, KeyError, TypeError, OSError, csv.Error) as exc:
        parser.error(str(exc))
