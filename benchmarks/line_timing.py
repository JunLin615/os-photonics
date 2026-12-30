"""One shared time edge per adjacent pair. #1110 comment 8234848497."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_timing import time_box
from os_photonics.line_segments import weight_box
from os_photonics.line_readback import render_force


def windows(delta):
    ranges = [(0, 0)]
    for k in (45, 90, 95):
        ranges.append((F(k-delta, 100), min(1, F(k+delta, 100))))
    ranges.append((1, 1))
    durations = [(max(0, c-b), d-a) for (a, b), (c, d) in zip(ranges, ranges[1:])]
    return [[str(a), str(b)] for a, b in ranges], [[str(a), str(b)] for a, b in durations]


def study(stream):
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged":
            continue
        gates = row["result"]["gates"]
        floor = arb(row["frame"]["floor_N"])
        for delta in (1, 3, 8):
            edges, durations = windows(delta)
            for mode in ("shared", "durations"):

                def hull(a, b):
                    values = [a, a, b, b]
                    if mode == "durations":
                        return weight_box(values, durations)
                    result = time_box(values, edges)
                    limits = []
                    for upper in (False, True):
                        x, y = (F(str((v.upper() if upper else v.lower()).fmpq())) for v in (a, b))
                        extreme = (max if upper else min)(t*x+(1-t)*y for t in map(F, edges[2]))
                        limits.append(arb(str(extreme)))
                    direct = limits[0].union(limits[1])
                    assert result.lower() == direct.lower() and result.upper() == direct.upper()
                    return result

                def interval(field):
                    return [hull(arb(x), arb(y)) for x, y in zip(*(g[field] for g in gates))]

                forces, imag = interval("force_N"), interval("imaginary")
                text, signs = render_force(forces, floor)
                yield dict(index=index, half=row["half"], n=row["n"], mode=mode, delta_ms=10*delta,
                           force_N=text, signs=signs, imaginary=imag,
                           covered=all(v.contains(arb(x)) for v, x in zip(forces, row["truth_N"])),
                           phase_covered=all(v.contains(arb(x)) for v, x in zip(imag, row["imaginary"])))


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, default=lambda x: x.str(more=True), allow_nan=False))
