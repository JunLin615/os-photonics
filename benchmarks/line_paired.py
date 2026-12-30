"""Same calibration for a pair of spectra. #1110 comment 8233858656."""
import json
import sys
from fractions import Fraction
from os_photonics.split_exposure import shared


def fractions(m, v, w):
    return [(1+m)/2, v, (1+w)/2]


def compare(stream):
    for row in map(json.loads, stream):
        if row["mode"] != "exact":
            continue
        source = fractions(*map(Fraction, row["moments"]))
        frame = row["frame"]
        for trial in row["shared"]:
            p = list(map(Fraction, trial["masses"]))
            t = list(map(Fraction, trial["positions"]))
            candidate = fractions(*(sum(a*b**j for a, b in zip(p, t))/sum(p) for j in (1, 2, 3)))
            trial["paired"] = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                                     red_pairs=list(zip(source, candidate)), alpha=frame["alpha"],
                                     nominal_counts=row["n"])
        yield row


if __name__ == "__main__":
    for row in compare(sys.stdin):
        print(json.dumps(row, allow_nan=False))
