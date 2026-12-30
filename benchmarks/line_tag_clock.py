"""Two independent anchor times and possible label swaps. #1110 comments 8235548013 and 8235562605."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_tag_clock import combine


def study(stream):
    centers = [F(".45"), F(".95")]
    stamps = [(t-F(".015"))/F("1.001") for t in centers]
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] == "pooled":
            continue
        swap = row["mode"] == "swapped"
        frame = row["frame"]
        truth = list(map(arb, row["truth_N"]))
        floor = arb(frame["floor_N"])
        expected = [1 if v > floor else -1 if v < -floor else 0 for v in truth]
        for anchor in (".001", ".3"):
            anchors = [(i, t-F(anchor), t+F(anchor)) for i, t in enumerate(map(F, [".015", "1.016"]))]
            for tol in (".001", ".3", ".5"):
                calibration = dict(timestamps_s=stamps[::-1] if swap else stamps, centers_s=centers,
                                   tolerance_s=tol, anchors=anchors, slope_range=[".9", "1.1"])
                out = combine(records=row["result"]["gates"], weights=frame["weights"],
                              floor_N=frame["floor_N"], calibration=calibration)
                for mode, result in (("fit", out), ("ordered", row["result"])):
                    decided = result["status"] in ("same", "opposite")
                    covered = "force_N" in result and all(arb(x).contains(v)
                                                          for x, v in zip(result["force_N"], truth))
                    yield dict(index=index, swapped=swap, mode=mode, anchor=anchor, tolerance=tol,
                               assignments=out["assignments"], expected=expected, covered=covered,
                               decided=decided, wrong=decided and result["signs"] != expected,
                               force_N=result.get("force_N"), signs=result.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study(sys.stdin):
            print(json.dumps(row, allow_nan=False))
