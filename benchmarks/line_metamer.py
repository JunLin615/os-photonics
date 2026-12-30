"""Seek opposing forces with identical observation laws. #1110 comment 8234200537."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_metamer import alternatives, mix, moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def signals(measure, paired):
    _, m, v, w = moments(measure)
    result = []
    for fraction, channel in zip(((1+m)/2, v, (1+w)/2), paired["channels"]):
        red = fraction+F(channel["split_shift"])
        assert 0 <= red <= 1
        for part, arm in zip((red, 1-red), channel["arms"]):
            result.append(part*F(paired["nominal"])*F(arm["efficiency"])*F(arm["gain"]))
    return result


def check(row, trial, k, basis, cache):
    p = F(row["p"])
    first = spectrum([row["s"], row["x"]], [p, 1-p])
    second = spectrum(trial["positions"], trial["masses"])
    a, b = arb(row["target_N"][k]), arb(trial["force_N"][k])
    weight = F(float(a/(a-b)))
    center = mix(first, second, weight)
    measures = list(alternatives(center, ["-.001", ".001"]))
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    for t in sorted(set().union(*measures)):
        if t not in cache:
            cache[t] = certify(basis=basis, limits=limits, mixing=".25", bias=row["bias"],
                               positions=[str(t)], masses=[1])["force_N"]

    def force(measure):
        return sum(arb(str(p))*cache[t][k] for t, p in measure.items())

    values = list(map(force, measures))
    low = min(range(len(values)), key=lambda i: float(values[i]))
    high = max(range(len(values)), key=lambda i: float(values[i]))
    paired = trial["paired"]
    assert paired["status"] == "compatible"
    target = signals(center, paired)
    assert signals(measures[low], paired) == target == signals(measures[high], paired)
    expected = []
    for name, channel in zip(("linear", "quadratic", "cubic"), paired["channels"]):
        time = F(row["frame"][name]["dark_duration_ratio"])
        for arm in channel["arms"]:
            x, y = map(F, arm["light_means"])
            expected.append(x+(y-x)*weight-F(arm["dark_mean"])/time)
    assert target == expected
    floor = arb(row["frame"]["floor_N"])
    return dict(reversal=values[low] < -floor and values[high] > floor, weight=str(weight),
                examined=len(values), moments=list(map(str, moments(center))),
                extrema=[dict(force_N=values[i].str(more=True),
                              positions=list(map(str, measures[i])),
                              masses=list(map(str, measures[i].values()))) for i in (low, high)])


def study(stream):
    bases, caches = {}, {}
    for i, row in enumerate(map(json.loads, stream)):
        for j, trial in enumerate(row["shared"]):
            if not trial["reversal"]:
                continue
            key = json.dumps(row["setup"], sort_keys=True)
            if key not in bases:
                bases[key] = prepare(**row["setup"])
            cache = caches.setdefault((key, row["bias"]), {})
            floor = arb(row["frame"]["floor_N"])
            for k, sign in enumerate(row["target_signs"]):
                if arb(row["target_N"][k])*sign > floor and arb(trial["force_N"][k])*sign < -floor:
                    yield dict(index=i, candidate=j, profile=k, **check(row, trial, k, bases[key], cache))


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, allow_nan=False), flush=True)
