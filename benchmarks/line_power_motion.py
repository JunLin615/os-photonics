"""Vary counter power without changing its mean. #1110 comment 8235460825."""
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_power_motion import analyze


def study(stream, sharp=False):
    bases = {}
    for row in map(json.loads, stream):
        if row["mode"] != "tagged":
            continue
        key = json.dumps(row["setup"], sort_keys=True)
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        basis = bases[key]
        frame = dict(row["frame"], constant_power_ratio=False)
        floor = arb(frame["floor_N"])
        limits = (".001", ".01", ".1")
        if sharp:
            limits += (".5", "1")
        for limit in limits:
            result = analyze(basis=basis, frame=frame, relative_limit=limit,
                             matched_power_weights=True, independent_phase_monitor=True)
            outputs = [("bounded", result), ("locked", row["result"])]
            if sharp:  # #1110 comment 8235521466
                outputs.append(("sharp", analyze(basis=basis, frame=frame, relative_limit=limit,
                                matched_power_weights=True, independent_phase_monitor=True, sharp=True)))
            for direction in (-1, 1):
                truth = []
                for model in basis:
                    total = arb(0)
                    for (a, b), d, sign in zip(model, row["delta"], (1, -1)):
                        for weight, side, shift in ((".9", -1, "-1/9"), (".1", 1, "1")):
                            p = 1+direction*sign*arb(limit)*arb(shift)
                            sine = (arb(str(d))+side*sign*arb(str(row["half"]))).cos()
                            total += arb(weight)*(a*(1-p)+b*sine*p.sqrt())
                    truth.append(total)
                expected = [1 if v > floor else -1 if v < -floor else 0 for v in truth]
                for mode, output in outputs:
                    covered = "force_N" in output and all(arb(x).contains(v)
                                                    for x, v in zip(output["force_N"], truth))
                    decided = output["status"] in ("same", "opposite")
                    wrong = decided and output["signs"] != expected
                    yield dict(pair=row["pair"], delta=row["delta"], half=row["half"], n=row["n"],
                               draw=row["draw"], direction=direction, limit=limit, mode=mode,
                               truth_N=[v.str(more=True) for v in truth], expected=expected,
                               result=output, covered=covered, decided=decided, wrong=wrong)


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin, sharp=sys.argv[1:] == ["--sharp"]):
            print(json.dumps(record, allow_nan=False))
