"""Prepare one simultaneous count pair for the coating footprint solver."""
from copy import deepcopy
from math import isfinite, log

from .glass_response import _poisson


def prepare(case, *, observation):
    """Return a replayable tolerance input or an explicit no-decision status."""
    alpha = observation["alpha"]
    if (observation.get("noise")!="poisson" or type(alpha) not in (float,int)
            or not 1e-12<=alpha<1 or not isinstance(observation.get("source"),str)
            or not observation["source"].strip()):
        raise ValueError("specify Poisson noise, source and error probability")
    request = deepcopy(case)
    spec = request["footprint"]["spot_marginals"]
    monitor = spec["monitor"]
    ratio = monitor["ratio"]
    if (case["task"]!="tolerance" or "range_W" in monitor or "counts" in monitor
            or {"numerator_e","denominator_e"}.intersection(ratio)):
        raise ValueError("supply an unpopulated monitor ratio")
    if monitor.get("simultaneous") is not True or monitor.get("saturated") is not False:
        return dict(status="unresolved",reason="timing or saturation")
    if observation.get("common_scale") is not True:
        return dict(status="unresolved",reason="relative calibration")
    # Union bound over both tails of each raw total Poisson mean.
    for name in ("numerator","denominator"):
        channel = observation[name]
        a,b = channel["dark_mean_e"]
        if not all(type(x) in (int,float) and isfinite(x) for x in (a,b)) or not 0<=a<=b:
            raise ValueError("expected ordered nonnegative mean dark counts")
        l,h = _poisson(channel["raw_e"],log(4/alpha))
        if h<a:
            return dict(status="incompatible",reason="dark mean above count interval")
        ratio[name+"_e"] = [max(0.,l-b),h-a]
    if ratio["denominator_e"][0]<=0:
        return dict(status="unresolved",reason="reference not separated from dark")
    monitor["counts"] = deepcopy(observation)
    return dict(status="prepared",request=request,alpha=alpha)


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(prepare(**json.load(sys.stdin)),allow_nan=False))
