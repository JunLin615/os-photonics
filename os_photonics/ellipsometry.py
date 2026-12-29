"""Offline import of one UTF-8 Psi/Delta table per acquisition and split."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path


def read_ellipsometry(path, *, source, specimen, instrument, kind, wavelength_unit,
                      angle_unit, reference, split):
    """Convert all angles (including uncertainties) to degrees without wrapping."""
    if any(not isinstance(s, str) or not s.strip() for s in (source, specimen, instrument)):
        raise ValueError("source, specimen and instrument required")
    if kind not in ("measured", "synthetic") or split not in ("fit", "holdout"):
        raise ValueError("invalid kind or split")
    if reference not in ("ray", "tangential"):
        raise ValueError("explicit ray or tangential reference required")
    if wavelength_unit not in ("nm", "um") or angle_unit not in ("deg", "rad"):
        raise ValueError("unsupported units")
    raw = Path(path).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    columns = reader.fieldnames or []
    required = {"wavelength", "angle"}
    channels = {name for name in ("psi", "delta") if name in columns}
    expected = required | channels | {"sigma_" + name for name in channels}
    if not channels or set(columns) != expected or len(columns) != len(expected):
        raise ValueError("expected wavelength,angle and unique channel/sigma pairs")

    def number(key):
        value = float(record[key])
        if key == "wavelength":
            value *= 1000 if wavelength_unit == "um" else 1
        elif angle_unit == "rad":
            value = math.degrees(value)
        if not math.isfinite(value):
            raise ValueError(f"nonfinite {key} at line {reader.line_num}")
        return value

    rows, seen = [], set()
    for record in reader:
        line = reader.line_num
        if None in record or None in record.values():
            raise ValueError(f"ragged row at line {line}")
        w, angle = number("wavelength"), number("angle")
        if w <= 0 or abs(angle) >= 90 or (w, angle) in seen:
            raise ValueError(f"invalid or duplicate conditions at line {line}")
        seen.add((w, angle))
        row = dict(wavelength_nm=w, angle_deg=angle, line=line, missing=[])
        for name in ("psi", "delta"):
            sigma = "sigma_" + name
            if not record.get(name, "").strip():
                if record.get(sigma, "").strip():
                    raise ValueError(f"orphan {sigma} at line {line}")
                row["missing"].append(name)
                continue
            value, uncertainty = number(name), number(sigma)
            if uncertainty <= 0 or (name == "psi" and not 0 <= value <= 90):
                raise ValueError(f"invalid {name} or uncertainty at line {line}")
            row[name + "_deg"] = value
            row[sigma + "_deg"] = uncertainty
        rows.append(row)
    if not rows:
        raise ValueError("empty ellipsometry table")
    return dict(source=source, specimen=specimen, instrument=instrument, kind=kind,
                split=split, reference=reference, input_wavelength_unit=wavelength_unit,
                input_angle_unit=angle_unit, raw_sha256=hashlib.sha256(raw).hexdigest(),
                rows=rows)


def samples(*tables):
    """Check all splits together and keep fully missing rows for prediction."""
    result, files, assignments = [], set(), {}
    for table in tables:
        digest = table["raw_sha256"]
        if digest in files:
            raise ValueError("duplicate raw file")
        files.add(digest)
        split = table["split"]
        for row in table["rows"]:
            w, angle = row["wavelength_nm"], row["angle_deg"]
            # Suppress roundoff from unit conversions, including signed zero.
            key = (table["specimen"].strip(), table["instrument"].strip(),
                   format(w, ".14g"), format(angle or 0.0, ".14g"))
            if assignments.setdefault(key, split) != split:
                raise ValueError(f"conditions shared across splits at {digest}/{row['line']}")
            meta = {k: v for k, v in table.items() if k != "rows"}
            meta.update(id=f"{digest}/{row['line']}", line=row["line"], missing=row["missing"])
            sample = dict(wavelength_nm=w, angle_deg=angle, provenance=meta)
            if len(row["missing"]) < 2:
                values = {k: v for k, v in row.items() if k.endswith("_deg") and k != "angle_deg"}
                sample["observation"] = {**meta, **values}
            result.append(sample)
    if not result:
        raise ValueError("provide one or more tables")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    for name in ("source", "specimen", "instrument", "kind", "split", "reference",
                 "wavelength-unit", "angle-unit"):
        parser.add_argument("--" + name, required=True)
    try:
        print(json.dumps(read_ellipsometry(**vars(parser.parse_args())), allow_nan=False))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
