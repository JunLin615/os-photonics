"""Replay JSONL separators from heat_separator without Physics or SciPy."""
import json
import sys
from fractions import Fraction
from os_photonics.source_separator import verify


def check(record, key):
    cert = record[key]
    if "gap" not in cert:
        if cert["status"] != "unresolved":
            raise ValueError("missing certificate")
        return "unresolved"
    table = record["table"]
    stop = table["training_rows"] if key == "training" else None
    gap = verify(matrix=table["matrix"][:stop], bands=table["bands"][:stop],
                 weights=cert["weights"], adjustment=cert["adjustment"],
                 base=table.get("base"), limit=table.get("limit"))
    status = "excluded" if gap > 0 else "unresolved"
    if gap != Fraction(cert["gap"]) or status != cert["status"]:
        raise ValueError("separator mismatch")
    return status


if __name__ == "__main__":
    for record in map(json.loads, sys.stdin):
        print(record["n"], record["limit"], check(record, "training"), check(record, "joint"))
