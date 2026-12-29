"""Prepare a passive-spectrum request from paired rate and slit calibrations."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path


def _records(path, fields):
    raw = Path(path).read_bytes()
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    if sorted(rows.fieldnames or []) != sorted(fields.split()):
        raise ValueError("incorrect or duplicate columns")
    result = []
    for row in rows:
        if None in row or any(v is None or not v.strip() for v in row.values()):
            raise ValueError(f"missing field or ragged row at line {rows.line_num}")
        if row["id"] != row["id"].strip():
            raise ValueError("ambiguous response id")
        result.append((rows.line_num, row))
    return result, hashlib.sha256(raw).hexdigest()


def _number(s):
    x = float(s)
    if not math.isfinite(x):
        raise ValueError("nonfinite data")
    return x


def _ratio(row):
    # One latent mean dark rate enters both sample and reference.
    endpoints = []
    for k in ("sample", "reference", "dark"):
        v = _number(row[k+"_e_s"])
        e = _number(row[k+"_bound_e_s"])
        if min(v, e) < 0 or not math.isfinite(v+e):
            raise ValueError("invalid mean rate or absolute error")
        endpoints.append((max(0., v-e), v+e))
    if endpoints[1][0] <= endpoints[2][1]:
        raise ValueError("reference not resolved above dark")
    ratios = [(s-d)/(r-d) for s, r, d in itertools.product(*endpoints)]
    lo, hi = min(ratios), max(ratios)
    if not all(map(math.isfinite, ratios)) or lo > 1 or hi < 0:
        raise ValueError("rates incompatible with a passive transmission")
    return max(lo, 0.), min(hi, 1.)


def read_slits(rates, profiles, *, source, specimen, instrument, kind,
               wavelength_unit, matched):
    """Read calibrated rate intervals. The response density includes source and QE."""
    if (matched is not True or kind not in ("measured", "synthetic") or
            wavelength_unit not in ("nm", "um") or
            any(not isinstance(s, str) or not s.strip() for s in (source, specimen, instrument))):
        raise ValueError("require matched response, provenance and wavelength units")
    lines, rates_hash = _records(rates, "id angle_deg polarization saturated "
        "sample_e_s sample_bound_e_s reference_e_s reference_bound_e_s dark_e_s dark_bound_e_s")
    shapes, shapes_hash = _records(profiles, "id wavelength relative_weight")
    if not 1 <= len(lines) <= 32:
        raise ValueError("expected 1 to 32 paired readings")
    readings, evidence, ids = [], [], {"target"}
    channel = None
    for line, row in lines:
        name = row["id"]
        if name in ids or row["saturated"] != "false":
            raise ValueError("duplicate id, reserved name or saturation not excluded")
        ids.add(name)
        current = _number(row["angle_deg"]), row["polarization"]
        if (abs(current[0]) >= 90 or current[1] not in ("s", "p", "unpolarized")
                or channel is not None and channel != current):
            raise ValueError("invalid or mixed optical channel")
        channel = current
        lo, hi = _ratio(row)
        readings.append(dict(id=name, T=(lo+hi)/2, abs_error_T=(hi-lo)/2+1e-14))
        evidence.append(dict(line=line, raw=row, interval=[lo, hi]))
    curves = {k: dict(source=source+" / "+shapes_hash+" / "+k, rows=[]) for k in ids}
    for line, row in shapes:
        if row["id"] not in ids:
            raise ValueError(f"unexpected profile at line {line}")
        points = curves[row["id"]]["rows"]
        w = _number(row["wavelength"])*(1000 if wavelength_unit == "um" else 1)
        y = _number(row["relative_weight"])
        if not (0 < w < math.inf and y >= 0 and (not points or w > points[-1][0])):
            raise ValueError("invalid wavelength order or weight")
        points.append([w, y])
    for curve in curves.values():
        if not 2 <= len(curve["rows"]) <= 512 or not any(y for _, y in curve["rows"]):
            raise ValueError("missing, empty or oversized profile")
    for reading in readings:
        reading["response"] = curves[reading["id"]]
    return dict(task="slitbound", source=source, kind=kind, specimen=specimen,
                instrument=instrument, angle_deg=channel[0], polarization=channel[1],
                readings=readings, target=curves["target"],
                import_evidence=dict(rates_sha256=rates_hash, profiles_sha256=shapes_hash,
                                     wavelength_unit=wavelength_unit, matched=matched,
                                     paired_rates=evidence))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rates")
    parser.add_argument("profiles")
    for field in ("source", "instrument", "specimen"):
        parser.add_argument("--"+field, required=True)
    parser.add_argument("--kind", required=True, choices=["measured", "synthetic"])
    parser.add_argument("--wavelength-unit", required=True, choices=["nm", "um"])
    parser.add_argument("--matched", action="store_true", required=True,
                        help="assert common dark, stable illumination and matched rate calibration")
    try:
        print(json.dumps(read_slits(**vars(parser.parse_args())), allow_nan=False))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
