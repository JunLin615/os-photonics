"""Find the first tolerance where the generating force can reverse. #1110 comment 8234971098."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_timing import time_box
from os_photonics.line_readback import render_force

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_time_witness import endpoints


def critical(a, b, floor):
    """Use A fraction .9 at nominal, and 0 or 1 at a saturating endpoint."""
    central = (9*a+b)/10
    if not abs(central) > floor:
        return dict(status="nominal_unresolved")
    s = 1 if central > 0 else -1
    crossings = {}
    for label, level in (("loss", floor), ("reversal", -floor)):
        events = []
        for side, end, limit in (("low", b, ".45"), ("high", a, ".05")):
            if s*end > level:
                continue
            if not s*end < level:
                return dict(status="endpoint_unresolved")
            time = arb(limit)*(s*central-level)/(s*central-s*end)
            events.append(dict(side=side, time_s=time))
        if len(events) > 1:
            raise ArithmeticError("opposing extrema inconsistent with nominal sign")
        crossings[label] = events[0] if events else None
    return dict(status="bounded", nominal_sign=s, **crossings)


def study(stream):
    bases, seen = {}, set()
    for row in map(json.loads, stream):
        key = row["pair"], row["half"], tuple(row["delta"])
        if row["mode"] != "tagged" or key in seen:
            continue
        seen.add(key)
        setup = json.dumps(row["setup"], sort_keys=True)
        if setup not in bases:
            bases[setup] = prepare(**row["setup"])
        basis = bases[setup]
        floor = arb(row["frame"]["floor_N"])
        steps = [s*arb(str(row["half"])) for s in (1, -1)]
        centers = [arb(str(d)) for d in row["delta"]]
        gates = [[(c+s*t).cos() for c, t in zip(centers, steps)] for s in (-1, 1)]
        forces = [[sum(b*v for (_, b), v in zip(model, signal)) for signal in gates] for model in basis]
        thresholds = [critical(a, b, floor) for a, b in forces]
        for ms in (100, 200, 400, 450):
            ranges = [[str(F(t+s, 1000)) for s in (-ms, ms)] for t in (0, 450, 900, 950, 1000)]
            unit = time_box([arb(i) for i in (1, 1, 0, 0)], ranges, True)
            witness = []
            for w, times in endpoints(ms):
                assert unit.contains(arb(str(w)))
                values = [arb(str(w))*a+arb(str(1-w))*b for a, b in forces]
                text, signs = render_force(values, floor)
                witness.append(dict(weight=str(w), times_s=times, force_N=text, signs=signs))
            flips = [x*y == -1 for x, y in zip(*(v["signs"] for v in witness))]
            for r, flip in zip(thresholds, flips):
                if r["status"] == "bounded":
                    edge = r["reversal"]
                    if edge is None or edge["time_s"] > arb(ms)/1000:
                        assert not flip
                    elif edge["time_s"] < arb(ms)/1000:
                        assert flip
            yield dict(pair=row["pair"], half=row["half"], delta=row["delta"], delta_ms=ms,
                       witnesses=witness, reversal=flips, thresholds=thresholds)


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, allow_nan=False, default=lambda v: v.str(more=True)))
