"""Design phase-cycle exposures from a separate pilot with simultaneous disks."""
from copy import deepcopy
from math import isfinite, sqrt

from .slit_counter import cycle


def allocate(coefficients, budget, minimum, maximum):
    """Minimize sum(c/sqrt(N)) at fixed total, with common box limits."""
    c = list(coefficients)
    if (not c or any(type(v) not in (int,float) or not isfinite(v) or v<0
                     for v in [*c,budget,minimum,maximum])
            or not minimum or not len(c)*minimum<=budget<=len(c)*maximum):
        raise ValueError("infeasible scales or invalid sensitivities")
    weights = [v**(2/3) for v in c]
    result = [minimum]*len(c)
    # Free coordinates are proportional to c^(2/3). If clipping spends
    # too much the multiplier must shrink, so lower hits are final.
    free = list(range(len(c)))
    remaining = budget
    while free:
        total = sum(weights[i] for i in free)
        if not total:
            for i in free:
                result[i] = min(maximum,max(minimum,remaining/len(free)))
            break
        for i in free:
            result[i] = min(maximum,max(minimum,remaining*(weights[i]/total)))
        cost = sum(result[i] for i in free)
        stop = minimum if cost>remaining else maximum
        fixed = [i for i in free if result[i]==stop]
        if not fixed or cost==remaining:
            break
        remaining -= stop*len(fixed)
        free = [i for i in free if i not in fixed]
    return result


def frames(case):
    """Mutable frame references in reading, block, axis and monitor order."""
    slit = case["slit"]
    out = {f"reading.{i}":r["frame"] for i,r in enumerate(slit["receiver"]["study"]["readings"])}
    out.update({"block."+k:v for k,v in sorted(slit["center"]["blocks"].items())})
    out.update({"axis."+k:slit["axes"][k] for k in ("real","imag")})
    for k,m in sorted(case["monitors"].items()):
        for side in ("forward","reverse"):
            out[k+"."+side] = m[side]
    return out


def design(pilot, budget, minimum, maximum):
    """Estimate noise costs by scaling one pilot frame at a time, without resampling."""
    def score(case):
        out = cycle(**case)
        audit = out.get("slit",{}).get("residual",{})
        p = audit.get("receiver",{}).get("projection",{})
        if "signed_lower" not in p:
            raise ValueError("need resolved pilot with residual projection")
        return p["signed_lower"]
    initial = score(pilot)
    keys = frames(pilot)
    costs = {}
    for key in keys:
        trial = deepcopy(pilot)
        frame = frames(trial)[key]
        n = frame["events_per_unit"]
        frame["events_per_unit"] *= 4
        frame["counts"] = [[4*v for v in pair] for pair in frame["counts"]]
        costs[key] = 2*sqrt(n)*max(0.,score(trial)-initial)
    plan = allocate(costs.values(),budget,minimum,maximum)
    return dict(signed_lower=initial,coefficients=costs,exposure=dict(zip(keys,plan)))
