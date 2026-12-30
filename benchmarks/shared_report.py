"""Replay line_triangle_finite output through the installed CLI, #1110 comment 8238523351."""
from fractions import Fraction as F
import json
import subprocess
import sys

from os_photonics.shared_counts import solve
from os_photonics.utilities import guide


def replay(red, records):
    rows = [row for row in map(json.loads, red) if row["nominal"] == 10**6 and row["truth"] == 0]
    assert len(rows) == 100
    example = guide("shared_counts")["example"]
    cases = {}
    for row in map(json.loads, records):
        key = tuple(row[k] for k in ("index", "truth", "n", "unknown"))
        label = str(row["candidate"])
        counts, expected = cases.setdefault(key, (row["counts"], {}))
        assert counts == row["counts"] and label not in expected
        expected[label] = {k: row[k] for k in ("status", "fractions", "order", "signal_counts",
                                                "backgrounds") if k in row}
    assert len(cases) == 160
    for (idx, truth, n, unknown), (counts, expected) in cases.items():
        candidates = {}
        for j, p in enumerate(map(F, rows[idx]["red"])):
            candidates[str(j)] = [str(F(".25")+p/2), str(F(".98")-p/2), ".615"]
        assert expected.keys() == candidates.keys()
        request = dict(example, counts=counts, nominal_counts=n, unknown_labels=unknown,
                       candidates=candidates, source="synthetic line_triangle_finite")
        report = solve(**request)
        run = subprocess.run([sys.executable, "-I", "-m", "os_photonics.shared_counts"],
                             input=json.dumps(request), capture_output=True, text=True, check=True)
        assert report == json.loads(run.stdout) and report["results"] == expected
        yield dict(index=idx, truth=truth, n=n, unknown=unknown, status=report["status"])


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as red:
        for row in replay(red, sys.stdin):
            print(json.dumps(row))
