"""Four independent signal and pilot swaps. #1110 comment 8235819041."""
from itertools import product
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_gate_dose import analyze, orders


def study(stream):
    bases = {}
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged":
            continue
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        frame = row["frame"]
        phases = frame["phases"]
        floor = arb(frame["floor_N"])
        truth = list(map(arb, row["truth_N"]))
        expected = [1 if v > floor else -1 if v < -floor else 0 for v in truth]
        for a, b in product(((0, 1), (1, 0)), repeat=2):
            gates = [dict(p, counts=phases[i]["counts"], pilot_counts=phases[j]["pilot_counts"])
                     for p, i, j in zip(phases, a, b)]
            assert all(len(orders([p[f] for p in gates], [0, 0], .0005)) == 2
                       for f in ("counts", "pilot_counts"))
            out = analyze(basis=bases[row["pair"]], frame=dict(frame, phases=gates),
                          label_alpha=.001, independent_schedule=True)
            options = [(r["signal"], r["pilot"]) for r in out["candidates"]]
            covered = "force_N" in out and all(arb(x).contains(y) for x, y in zip(out["force_N"], truth))
            decided = out["status"] in ("same", "opposite")
            yield dict(index=index, signal=a, pilot=b, candidates=options,
                       retained=(list(a), list(b)) in options, covered=covered,
                       decided=decided, wrong=decided and out["signs"] != expected,
                       status=out["status"], force_N=out.get("force_N"), signs=out.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study(sys.stdin):
            print(json.dumps(row, allow_nan=False))
