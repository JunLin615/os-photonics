"""Bind a UTF-8 current log to predeclared gated film observations."""
from argparse import ArgumentParser
from csv import DictReader
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
import sys


def ingest(plan, csv_text, *, source, permission, kind):
    """Join by planned id. Neither training roles nor targets come from the log."""
    if (not source.strip() or not permission.strip() or kind not in ("measured", "synthetic")
            or not plan):
        raise ValueError("declare source, usage permission, kind and planned observations")
    stream = DictReader(StringIO(csv_text.removeprefix("\ufeff"), newline=""), strict=True)
    required = {"id", "acquisition", "receiver", "clock_s", "current_A", "half_width_A"}
    if not stream.fieldnames or len(stream.fieldnames) != len(required) or set(stream.fieldnames) != required:
        raise ValueError("expected columns "+", ".join(sorted(required)))
    readings = {}
    seen = set()
    digest = sha256(csv_text.encode("utf-8")).hexdigest()
    for row in stream:
        if None in row or any(not v or v.strip() != v for v in row.values()):
            raise ValueError("malformed reading")
        key = row["id"]
        acquisition = row["acquisition"]
        if key in readings or acquisition in seen:
            raise ValueError("duplicate id or acquisition")
        seen.add(acquisition)
        t, y, dy = (float(row[k]) for k in ("clock_s", "current_A", "half_width_A"))
        if dy < 0 or not all(map(isfinite, (t, y-dy, y+dy))):
            raise ValueError("invalid reading interval")
        readings[key] = dict(receiver=row["receiver"], clock_s=t, interval_A=[y-dy, y+dy],
                             source=source, kind=kind, permission=permission,
                             acquisition=acquisition, csv_sha256=digest, end_line=stream.line_num)
    result = []
    for item in plan:
        reading = readings.pop(item["id"], None)
        if (not reading or item["split"] not in ("standard", "anchor", "hot", "blind")
                or item["receiver"] != reading["receiver"]
                or set(item).intersection(reading) != {"receiver"}):
            raise ValueError("need one matching reading per unfilled observation")
        result.append(dict(item, **reading))
    if readings:
        raise ValueError("unplanned readings")
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("csv_file")
    args = parser.parse_args()
    with open(args.csv_file, encoding="utf-8", newline="") as stream:
        print(json.dumps(ingest(csv_text=stream.read(), **json.load(sys.stdin)), allow_nan=False))
