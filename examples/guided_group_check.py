"""Evaluate frozen grouped projections against bounded spectral tails."""
import json
import sys
import numpy as np
from guided_group import DRIVES
from guided_tail import differential


def report(rows):
    assert [r["hz"] for r in rows] == DRIVES
    methods = ("raw", "direct", "projected")
    counts = {k: [] for k in methods}
    for row in rows:
        ref, tail = differential(row["hz"], 256)
        lower = np.maximum(0., abs(ref)-tail)
        for method in methods:
            values = [complex(*v) for v in row[method]]
            error = np.array([*values, sum(values)])-ref
            passed = abs(error)+tail <= .05*lower+1e-22
            print(row["hz"], method, "error m", error, "bound m", tail, "passed", passed)
            counts[method].append(passed)
    for key, cases in counts.items():
        print("counts", key, np.sum(cases, axis=0), np.all(cases, axis=1))


if __name__ == "__main__":
    report(json.load(sys.stdin))
