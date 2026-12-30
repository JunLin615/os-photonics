"""Conditional fixed-pair lower bounds near the force floor. #1110 comment 8234146285."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys
from flint import arb, ctx
from os_photonics.line_likelihood import compare


def interpolate(a, b, weight):
    return a+(b-a)*weight


def moments(row, trial):
    weights = list(map(F, trial["masses"]))
    t = list(map(F, trial["positions"]))
    candidate = [sum(p*x**k for p, x in zip(weights, t))/sum(weights) for k in (1, 2, 3)]
    return list(zip(map(F, row["moments"]), candidate))


def means(row, trial, weights):
    paired = trial["paired"]
    if paired["status"] != "compatible":
        raise ValueError("require shared calibration")
    pairs = moments(row, trial)
    channels = [row["frame"][k] for k in ("linear", "quadratic", "cubic")]
    output, counts = [], []
    for j, (channel, calibration) in enumerate(zip(channels, paired["channels"])):
        x = [interpolate(*pairs[j], w) for w in weights]
        red = [F(calibration["split_shift"])+(m if j == 1 else (1+m)/2) for m in x]
        assert 0 <= min(red) <= max(red) <= 1
        for side, arm in enumerate(calibration["arms"]):
            rate = F(paired["nominal"])*F(arm["efficiency"])*F(arm["gain"])
            dark = F(arm["dark_mean"])
            readout = [rate*(1-r if side else r)+dark/F(channel["dark_duration_ratio"]) for r in red]
            assert readout == [interpolate(*map(F, arm["light_means"]), w) for w in weights]
            output.extend((readout, [dark]*2))
            counts.extend((channel["counts"][side], channel["dark_counts"][side]))
    return compare(means=output, counts=counts, risk=row["frame"]["alpha"],
                   repetitions=[1, 16, 1024, 65536])


def example():
    from os_photonics.line_report import solve
    path = Path(__file__).resolve().parents[1]/"examples/line_alternatives.json"
    request = json.loads(path.read_text())
    a, b = request["alternatives"]["spectra"]
    p, t = list(map(F, a["masses"])), list(map(F, a["positions"]))
    exact = [str(sum(u*x**j for u, x in zip(p, t))/sum(p)) for j in (1, 2, 3)]
    result = solve(**request)["alternatives"]
    first, second = result["candidates"]
    trial = dict(b, reversal=bool(result["reversed_profiles"]), force_N=second["force_N"],
                 paired=result["shared_calibration"])
    return dict(frame=request["frame"], shared=[trial], target_signs=first["signs"],
                target_N=first["force_N"], moments=exact)


def study(rows):
    for index, row in enumerate(rows):
        for j, trial in enumerate(row["shared"]):
            if not trial["reversal"]:
                continue
            floor = arb(row["frame"]["floor_N"])
            for k, (src, alt) in enumerate(zip(row["target_N"], trial["force_N"])):
                a, b = arb(src), arb(alt)
                sign = row["target_signs"][k]
                if not (a*sign > floor and b*sign < -floor):
                    continue
                weights = []
                for goal in (2*sign*floor, -2*sign*floor):
                    w = F(float((goal-a)/(b-a)))
                    weights.append(min(F(1), max(F(0), w)))
                values = [interpolate(a, b, arb(str(w))) for w in weights]
                valid = values[0]*sign > floor and values[1]*sign < -floor
                result = means(row, trial, weights) if valid else {}
                yield dict(index=index, candidate=j, profile=k, weights=list(map(str, weights)),
                           force_N=[v.str(more=True) for v in values], verified=valid, **result)


if __name__ == "__main__":
    with ctx.workprec(224):
        rows = [example()] if sys.argv[1:] == ["--example"] else map(json.loads, sys.stdin)
        for record in study(rows):
            print(json.dumps(record, allow_nan=False))
