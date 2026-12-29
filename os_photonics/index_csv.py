"""Import passive complex-index observations for oscfit."""
import csv
import hashlib
import io
import math
from pathlib import Path


def read_index(path, *, source, kind, material_id, instrument, wavelength_unit):
    """Read dimensionless n,k (positive extinction), retaining raw file identity."""
    if kind not in ("synthetic", "measured") or not all(
        isinstance(x, str) and x.strip() for x in (source, material_id, instrument)
    ):
        raise ValueError("missing sample provenance")
    if wavelength_unit not in ("nm", "um"):
        raise ValueError("expected nm or um")
    raw = Path(path).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    fields = ("wavelength", "n", "k", "sigma_n", "sigma_k", "split")
    if len(reader.fieldnames or []) != len(fields) or set(reader.fieldnames) != set(fields):
        raise ValueError("expected unique columns " + ", ".join(fields))
    rows, seen = [], set()
    for item in reader:
        if None in item or None in item.values() or item["split"] not in ("fit", "holdout"):
            raise ValueError(f"malformed row at line {reader.line_num}")
        w, n, k, sn, sk = (float(item[key]) for key in fields[:-1])
        w *= 1000 if wavelength_unit == "um" else 1
        if (not all(math.isfinite(x) for x in (w, n, k, sn, sk))
                or min(w, n, sn, sk) <= 0 or k < 0 or w in seen):
            raise ValueError(f"invalid or duplicate index sample at line {reader.line_num}")
        seen.add(w)
        rows.append(dict(wavelength_nm=w, n=n, k=k, sigma_n=sn, sigma_k=sk,
                         split=item["split"], line=reader.line_num))
    if not rows:
        raise ValueError("empty index table")
    return dict(kind=kind, source=source, instrument=instrument, material_id=material_id,
                sha256=hashlib.sha256(raw).hexdigest(), wavelength_unit=wavelength_unit,
                observations=rows)
