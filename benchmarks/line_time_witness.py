"""Changing target times with unchanged gate observations. #1110 comment 8234948546."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_readback import render_force


def endpoints(delta_ms):
    d, a, b, c = F(delta_ms, 1000), F(45, 100), F(9, 10), F(95, 100)
    center = (0, a, b, c, 1)
    limits = (b-2*d, min(1, b+2*d))
    last = 1-d
    top = min(b+d, last)
    times = ((d, a, b-d, c, 1+d), (-d, a, top, min(last, max(top, c)), last))
    for target, t in zip(limits, times):
        assert all(abs(x-y) <= d for x, y in zip(center, t))
        assert list(t) == sorted(t) and (t[2]-t[0])/(t[-1]-t[0]) == target
        yield target, list(map(str, t))


def study(windows, records):
    cache = {}
    for row in map(json.loads, windows):
        if row["mode"] != "independent":
            continue
        record = records[row["index"]]
        key = json.dumps(record["setup"], sort_keys=True)
        if key not in cache:
            cache[key] = prepare(**record["setup"])
        basis = cache[key]
        floor = arb(record["frame"]["floor_N"])
        steps = [s*arb(str(record["half"])) for s in (1, -1)]
        centers = [arb(str(d)) for d in record["delta"]]
        gates = [[(c+s*t).cos() for c, t in zip(centers, steps)] for s in (-1, 1)]

        def evaluate(weight):
            imag = [arb(str(weight))*x+arb(str(1-weight))*y for x, y in zip(*gates)]
            return [sum(b*v for (_, b), v in zip(model, imag)) for model in basis]

        nominal = evaluate(F(9, 10))
        assert all(v.overlaps(arb(t)) for v, t in zip(nominal, record["truth_N"]))
        witnesses = []
        for w, times in endpoints(row["delta_ms"]):
            values = evaluate(w)
            assert all(arb(bound).contains(v) for bound, v in zip(row["force_N"], values))
            raw, signs = render_force(values, floor)
            witnesses.append(dict(weight=str(w), times_s=times, force_N=raw, signs=signs))
        (a, b), (x, y) = [r["signs"] for r in witnesses]
        yield dict(index=row["index"], half=row["half"], n=row["n"], delta_ms=row["delta_ms"],
                   unresolved=0 in row["signs"], witnesses=witnesses,
                   reversals=[a*x == -1, b*y == -1], relation_changed=a*b*x*y == -1,
                   touches_floor=0 in (a, b, x, y))


if __name__ == "__main__":
    with ctx.workprec(224), open(sys.argv[1]) as tags:
        for result in study(sys.stdin, list(map(json.loads, tags))):
            print(json.dumps(result, allow_nan=False))
