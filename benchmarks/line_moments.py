"""Spectral moment dependence. #1110 comment 8231884655."""
import json
from pathlib import Path
import sys
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import rows, status


def study():
    for row in rows(".025"):
        for name in ("coupled_N", "rms_N"):
            row[name[:-2]] = status([b[name] for b in row["bounds"]])
        witnesses = []
        for mass in (1, arb(1)/4):
            for sign in (-1, 1):
                offset = sign*arb(".0002")/arb(".05")
                means = []
                for check, result in zip(row["controls"], row["bounds"]):
                    a, b, c = check["points_N"]
                    value = (a*(mass-offset)+c*(mass+offset))/2+b*(1-mass)
                    assert result["coupled_N"].contains(value)
                    if mass < 1:
                        assert result["rms_N"].contains(value)
                    means.append(value)
                witnesses.append(dict(mass=mass, sign=sign, means_N=means, status=status(means)))
        yield dict(row, witnesses=witnesses)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
