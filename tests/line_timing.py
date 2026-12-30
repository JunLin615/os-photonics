"""Overlapping time-edge ranges and all endpoint assignments."""
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_timing import time_box
from os_photonics.line_segments import replay

with ctx.workprec(224):
    bounds = [[-2, -2], [-2, 3], [-1, 1], [0, 4], [4, 4]]
    c = [3, -2, 4, -5]
    values = []
    nodes = sorted(set(x for b in bounds for x in b))
    for t in product(nodes, repeat=3):
        times = (-2, *t, 4)
        if sorted(times) == list(times) and all(a <= v <= b for v, (a, b) in zip(times, bounds)):
            values.append(F(sum(x*(b-a) for x, a, b in zip(c, times, times[1:])), 6))
    hull = time_box(list(map(arb, c)), bounds)
    assert all(hull.contains(arb(str(v))) for v in values)
    assert abs(float(hull.lower())-float(min(values))) < 1e-7
    assert abs(float(hull.upper())-float(max(values))) < 1e-7
    for bad in ([[0, 0], [2, 3], [0, 1], [4, 4]], [[0, 1], [2, 2]], [[0, 0], [-1, 1], [2, 2]]):
        try:
            time_box([arb(0)]*(len(bad)-1), bad)
        except ValueError:
            continue
        raise AssertionError(bad)

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())
args = dict(case["frame"], basis=prepare(**case["setup"]))
timed = replay(**args, boundary_ranges_s=[[0, 0], [".89", ".91"], [1, 1]])
weighted = replay(**args, weight_ranges=[[".89", ".91"], [".09", ".11"]])
assert timed == weighted

variable = replay(**args, nominal_window_s=[0, 1],
                  boundary_ranges_s=[["-.005", ".005"], [".895", ".905"], [".995", "1.005"]])
assert variable == weighted
