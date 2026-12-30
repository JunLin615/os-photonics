"""Common admixture after a near-zero search. #1110 comment 8234267592."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_metamer import mix, moments, spectrum

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_metamer import signals


def encode(measure):
    scale = lcm(*(p.denominator for p in measure.values()))
    return dict(positions=list(map(str, measure)), masses=[int(scale*p) for p in measure.values()])


def improve(row, record):
    trial = row["shared"][record["candidate"]]
    k = record["profile"]
    p = F(row["p"])
    ends = [spectrum([row["s"], row["x"]], [p, 1-p]), spectrum(trial["positions"], trial["masses"])]
    forces = [arb(row["target_N"][k]), arb(trial["force_N"][k])]
    measures = [spectrum(e["positions"], e["masses"]) for e in record["extrema"]]
    low, high = [arb(e["force_N"]) for e in record["extrema"]]
    mid = (float(low)+float(high))/2
    choices = []
    for j, f in enumerate(forces):
        weights = [F(0), F(1)]
        if mid != float(f):
            weights.append(F(mid/(mid-float(f))))
        for w in weights:
            if 0 <= w <= 1:
                a, b = arb(str(1-w)), arb(str(w))
                x, y = a*low+b*f, a*high+b*f
                choices.append((min(-float(x), float(y)), j, w, x, y))
    _, j, w, x, y = max(choices, key=lambda c: c[0])
    left, right = [mix(m, ends[j], w) for m in measures]
    paired = trial["paired"]
    assert moments(left) == moments(right)
    assert signals(left, paired) == signals(right, paired)
    floor = arb(row["frame"]["floor_N"])
    return dict(index=record["index"], candidate=record["candidate"], profile=k, endpoint=j,
                weight=str(w), reversal=x < -floor and y > floor, spectra=[encode(left), encode(right)],
                force_N=[v.str(more=True) for v in (x, y)])


def request(row, result):
    return dict(model="continuous", setup=row["setup"], frame=row["frame"], instrument_floor_N="1e-22",
                alternatives=dict(independent_poisson=True, nominal_counts=row["n"], mixing=".25",
                                  bias=row["bias"], spectra=result["spectra"]))


if __name__ == "__main__":
    with ctx.workprec(224), open(sys.argv[1]) as stream:
        rows = list(map(json.loads, stream))
        for record in map(json.loads, sys.stdin):
            if record["reversal"]:
                continue
            row = rows[record["index"]]
            result = improve(row, record)
            if sys.argv[2:] == ["--example"]:
                print(json.dumps(request(row, result), allow_nan=False))
                break
            print(json.dumps(result, allow_nan=False))
