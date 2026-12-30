"""Independent gate centroids. #1110 comment 8232829221."""
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare, replay

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_gain_gates import study


def compare(skew):
    basis = {}
    for row in study(translation=True, skew=skew):
        yield row
        mode, direction, error = row["mode"].split("/")
        if mode != "support":
            continue
        if row["pair"] not in basis:
            basis[row["pair"]] = prepare(**row["setup"])
        power = row["frame"]["power"]
        for radius in (".002", ".011"):
            fit = dict(power["calibration"], centroid_offset_s=[0, "-.08" if skew else 0, 0],
                       centroid_error_s=[radius]*3)
            frame = dict(row["frame"], power=dict(power, calibration=fit))
            out = replay(basis=basis[row["pair"]], **frame)
            covered = "force_N" in out and all(
                arb(x).contains(arb(y)) for x, y in zip(out["force_N"], row["truth_N"]))
            yield dict(row, frame=frame, result=out, covered=covered,
                       mode="/".join((radius, direction, error)),
                       ratios_covered="power_ratio" in out and all(
                           arb(p).contains(1) for p in out["power_ratio"]))


if __name__ == "__main__":
    with ctx.workprec(224):
        for distorted in (False, True):
            for result in compare(distorted):
                print(json.dumps(dict(skew=distorted, **result), allow_nan=False))
