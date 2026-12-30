"""Installed report and paired-scale coverage. #7 8237350294."""
from fractions import Fraction as F
import json
from os_photonics.color_report import solve
import argparse
import sys


def cases():
    from ramp_standards import exposures
    for n, sign, i, args, refs in exposures():
        if n < 10**10 and i >= 4:
            continue
        colors = [dict(samples=list(state["cells"][0].values()), reference=ref,
                       reference_share=[.498, .502], gain=[.86, 1.14])
                  for state, ref in zip(args["states"], refs)]
        yield n, sign, i, dict(colors=colors, risk=.01, power_W=.001, reference_scale=[.995, 1.005],
                               source="synthetic scale drift", kind="synthetic",
                               independent=True, stationary=True, linear_poisson=True,
                               unsaturated=True, shared_ratio=True, matched_samples=True,
                               shared_gain=True, dual=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--emit", action="store_true")
    group.add_argument("--stdin", action="store_true")
    options = parser.parse_args()
    records = map(json.loads, sys.stdin) if options.stdin else cases()
    for n, sign, i, args in records:
        if options.emit:
            print(json.dumps([n, sign, i, args], allow_nan=False))
            continue
        row = solve(**args)
        lo, hi = map(F, row["difference_W"])
        print(json.dumps(dict(n=n, mode=sign, i=i, covers=lo <= F("2e-6") <= hi, **row)), flush=True)
