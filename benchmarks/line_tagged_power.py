"""Joint replay of power and label uncertainty. #1110 comment 8235593752."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_tagged_power import replay


def study(stream, reference):
    def key(row):
        return row["pair"], tuple(row["delta"]), row["half"], row["n"], row["draw"]

    targets = {(key(r), r["limit"], r["direction"]): r for r in map(json.loads, reference)
               if r["mode"] == "sharp"}
    bases = {}
    stamps = [(F(t)-F(".015"))/F("1.001") for t in (".45", ".95")]
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] == "pooled":
            continue
        swap = row["mode"] == "swapped"
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        frame = dict(row["frame"], constant_power_ratio=False)
        for tol in (".001", ".5"):
            cal = dict(timestamps_s=stamps[::-1] if swap else stamps, centers_s=[".45", ".95"],
                       anchors=[[0, ".014", ".016"], [1, "1.015", "1.017"]],
                       slope_range=[".9", "1.1"], tolerance_s=tol)
            for d in (".01", ".1", "1"):
                result = replay(basis=bases[row["pair"]], frame=frame, calibration=cal, relative_limit=d,
                                independent_phase_monitor=True, matched_power_weights=True)
                for direction in (-1, 1):
                    target = targets[key(row), d, direction]
                    covered = all(arb(x).contains(arb(v)) for x, v in zip(result["force_N"], target["truth_N"]))
                    if tol == ".001":
                        assert result["signs"] == target["result"]["signs"]
                    decided = 0 not in result["signs"]
                    yield dict(index=index, swapped=swap, direction=direction, tolerance=tol, limit=d,
                               assignments=len(result["assignments"]), force_N=result["force_N"],
                               signs=result["signs"], covered=covered, decided=decided,
                               wrong=decided and result["signs"] != target["expected"])


if __name__ == "__main__":
    with ctx.workprec(224), Path(sys.argv[1]).open() as reference:
        for record in study(sys.stdin, reference):
            print(json.dumps(record, allow_nan=False))
