"""Check fixed sign reversals against all original count intervals. #1110 comment 8233517634."""
from fractions import Fraction
import json
import sys
from os_photonics.split_exposure import fit


def check(row, raw):
    n = row["n"]
    frame = row["frame"]
    fractions = [(1+raw[0])/2, raw[1], (1+raw[2])/2]
    return {k: fit(channels=[frame[j] for j in ("linear", "quadratic", "cubic")],
                   red_fractions=fractions, alpha=frame["alpha"], nominal_range=limits)
            for k, limits in (("unknown", None), ("exact", [n, n]), ("001", [n-1000, n+1000]),
                              ("01", [n-10000, n+10000]))}


def compare(stream):
    for row in map(json.loads, stream):
        row["original"] = check(row, list(map(Fraction, row["moments"])))
        for case in row.get("trials", []):
            p = list(map(Fraction, case["masses"]))
            t = list(map(Fraction, case["positions"]))
            raw = [sum(w*x**k for w, x in zip(p, t))/sum(p) for k in (1, 2, 3)]
            case["fits"] = check(row, raw)
        yield row


if __name__ == "__main__":
    for row in compare(sys.stdin):
        print(json.dumps(row, allow_nan=False))
