"""Four local quadratic hulls for one delayed 121 ambiguity. #7 8232217824."""
import json
import sys
from heat_quadratic import cases, U, V, SIGNS


def audit(record):
    if (record["n"] != 8 or record["axis"] != "x" or record["kind"] != "interior"
            or record["pair"] != [-1, 0, 1] or record["weights"][0] != [.5, -.5]):
        return
    endpoints = [[], []]
    for s, t in SIGNS:
        offset, adjust = s*U/2, t*V/2
        for row in cases(record, offset, adjust, U/2, V/2):
            endpoints[row["endpoint"]].append(dict(start_center=offset, width_center=adjust, **row))
    for k, blocks in enumerate(endpoints):
        if len(blocks) != 4:
            raise ValueError("expected one 121 pair")
        ok = all(r["certificate"]["status"] == "excluded" for r in blocks)
        yield dict(endpoint=k, status="excluded" if ok else "unresolved", blocks=blocks)


if __name__ == "__main__":
    for record in map(json.loads, sys.stdin):
        for result in audit(record):
            print(json.dumps(result, allow_nan=False))
