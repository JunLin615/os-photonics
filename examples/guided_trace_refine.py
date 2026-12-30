"""Refine the joint shutter and index comparison without changing power intervals."""
import json
import sys
from os_photonics.guided_trace_refine import refine


if __name__ == "__main__":
    for line in sys.stdin:
        prior = json.loads(line)
        case = prior["input"]
        if case["rounding"]["center_ns"] == 1000:
            row = refine(case=case, factor=2)
            if row["coarse"] != prior:
                raise AssertionError("coarse report changed")
            print(json.dumps(row), flush=True)
