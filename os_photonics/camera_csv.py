"""Register sparse camera maps on a declared row/column grid."""
import csv
import hashlib
import io
import math
from pathlib import Path


CALIBRATION = ("dark_DN", "dark_sigma_DN", "flat_DN", "flat_sigma_DN", "read_sigma_DN",
               "electrons_per_DN", "saturation_DN")


def load(path):
    """Embed exact UTF-8 text, retaining a BOM and CRLF if present."""
    return Path(path).read_bytes().decode("utf-8")


def parse(text, shape, *, calibration=False):
    """Return maps and row provenance. Missing and explicitly blank values stay null."""
    if (not isinstance(text, str) or not isinstance(shape, list) or len(shape) != 2 or
            any(type(n) is not int or n < 1 for n in shape)):
        raise ValueError("expected camera CSV text and [rows, columns]")
    rows, columns = shape
    names = CALIBRATION if calibration else ("raw_DN",)
    table = csv.DictReader(io.StringIO(text.removeprefix("\ufeff"), newline=""), strict=True)
    if sorted(table.fieldnames or []) != sorted(["row", "column", *names]):
        raise ValueError("invalid camera CSV header")
    lines = [[None]*columns for _ in range(rows)]
    maps = {key: [[None]*columns for _ in range(rows)] for key in names}
    for entry in table:
        if None in entry or None in entry.values():
            raise ValueError(f"ragged camera row at line {table.line_num}")
        j, i = int(entry["row"]), int(entry["column"])
        if not 0 <= j < rows or not 0 <= i < columns or lines[j][i] is not None:
            raise ValueError(f"invalid or repeated camera cell at line {table.line_num}")
        lines[j][i] = table.line_num
        for key in names:
            if entry[key].strip():
                value = float(entry[key])
                if not math.isfinite(value):
                    raise ValueError(f"nonfinite camera value at line {table.line_num}")
                maps[key][j][i] = value
    return maps, dict(sha256=hashlib.sha256(text.encode("utf-8")).hexdigest(), lines=lines)


def attach(calibration, observations, shape):
    """Expand embedded CSV records before pixelcal. Do not overwrite explicit maps."""
    provenance = []

    def expand(record, is_calibration):
        if "csv_text" not in record:
            return record
        if "shape" not in record or record["shape"] != shape:
            raise ValueError("camera CSV shape must match detector")
        copy = dict(record)
        maps, info = parse(copy.pop("csv_text"), shape, calibration=is_calibration)
        if copy.keys() & maps.keys():
            raise ValueError("supply either camera CSV or explicit maps")
        ids = [copy["dark_id"], copy["flat_id"]] if is_calibration else [copy["id"]]
        provenance.append(dict(info, ids=ids))
        return dict(copy, **maps)

    cal = expand(calibration, True)
    frames = [expand(frame, False) for frame in observations]
    return cal, frames, provenance
