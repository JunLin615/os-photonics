"""Independent and common time shifts. #1110 comment 8234898850."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_timing import time_box
from os_photonics.line_readback import render_force


def study(stream):
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged":
            continue
        gates = row["result"]["gates"]
        floor = arb(row["frame"]["floor_N"])
        for delta in (1, 3, 8):
            for mode in ("independent", "common"):
                endpoints = (0, 45, 90, 95, 100)
                shifts = (-delta, delta) if mode == "independent" else (delta, delta)
                ranges = [[str(F(t+s, 100)) for s in shifts] for t in endpoints]
                spread = 2*delta if mode == "independent" else 0
                weights = (F(90-spread, 100), min(F(1), F(90+spread, 100)))

                def hull(a, b):
                    result = time_box([a, a, b, b], ranges, variable_window=True)
                    limits = []
                    for upper in (False, True):
                        x, y = (F(str((v.upper() if upper else v.lower()).fmpq())) for v in (a, b))
                        r = (max if upper else min)(t*x+(1-t)*y for t in weights)
                        limits.append(arb(str(r)))
                    direct = limits[0].union(limits[1])
                    assert direct.lower() == result.lower() and direct.upper() == result.upper()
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
