"""Worst-case pilot half-width brackets. #1110 comment 8234304524."""
import json
import sys
from jones_pilot_bias import trial


def bracket(row):
    def probe(radius):
        return next(trial(row, [radius]))["possible"]

    lo, hi = 1/256, 1/128
    low, high = probe(lo), probe(hi)
    if low["status"] != "incompatible" or high["status"] != "compatible":
        raise ArithmeticError("could not reproduce initial bracket")
    trace = []
    for _ in range(10):
        mid = (lo+hi)/2
        result = probe(mid)
        trace.append([mid, result["status"], result["weight_boxes"]])
        if result["status"] == "incompatible":
            lo, low = mid, result
        elif result["status"] == "compatible":
            hi, high = mid, result
        else:
            break
    return dict(row, excluded_radius=lo, exclusion=low, witness_radius=hi,
                witness=high, trace=trace, reached_width=hi-lo <= 1/262144)


if __name__ == "__main__":
    for line in sys.stdin:
        case = json.loads(line)
        if case["control"] == "opposite" and case["fitted"]["status"] == "compatible":
            print(json.dumps(bracket(case), allow_nan=False), flush=True)
