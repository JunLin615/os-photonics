"""Reoptimize one source across multiple regional measurements. #7 8232452783."""
from itertools import product
import json
import sys
from heat_single import single, DELAYS


def compare(record):
    if (record["n"] != 12 or record["axis"] != "z" or record["pair"] != [-2, 1, 2]
            or record["weights"][0] != [1, 0]):
        return
    times = range(len(DELAYS))
    cold = [5, 6, 9, 10]
    schedules = [list(product(t, r)) for t, r in (
        (times, [5]), ([0], [5, 9]), (times, [5, 9]),
        ([0], cold), (times, cold), (times, range(5, 13)))]
    yield from single(record, schedules)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in compare(row):
            print(json.dumps(result, allow_nan=False), flush=True)
