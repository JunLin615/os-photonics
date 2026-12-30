"""Design phase-cycle exposures from a separate pilot with simultaneous disks."""
from copy import deepcopy
from math import isfinite, sqrt

from .slit_counter import cycle


def allocate(coefficients, budget, minimum, maximum, *, rates=None):
    """Minimize sum(c/sqrt(N)) at fixed summed rate*N, with common box limits."""
    c = list(coefficients)
    rates = [1.]*len(c) if rates is None else list(rates)
    if (not c or len(c)!=len(rates)
            or any(type(v) not in (int,float) or not isfinite(v) or v<=0 for v in rates)
            or any(type(v) not in (int,float) or not isfinite(v) or v<0
                     for v in [*c,budget,minimum,maximum])
            or not minimum or not sum(rates)*minimum<=budget<=sum(rates)*maximum):
        raise ValueError("infeasible scales or invalid sensitivities")
    weights = [(v/r)**(2/3) for v,r in zip(c,rates)]
    result = [minimum]*len(c)
    # Free coordinates are proportional to (c/rate)^(2/3). If clipping spends
    # too much the multiplier must shrink, so lower hits are final.
    free = list(range(len(c)))
    remaining = budget
    while free:
        total = sum(weights[i]*rates[i] for i in free)
        if not total:
            for i in free:
                result[i] = min(maximum,max(minimum,remaining/sum(rates[j] for j in free)))
            break
        for i in free:
            result[i] = min(maximum,max(minimum,remaining*(weights[i]/total)))
        cost = sum(result[i]*rates[i] for i in free)
        stop = minimum if cost>remaining else maximum
        fixed = [i for i in free if result[i]==stop]
        if not fixed or cost==remaining:
            break
        remaining -= stop*sum(rates[i] for i in fixed)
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


def _sensitivity(pilot, joint=False):
    """Estimate noise costs by scaling one pilot frame at a time, without resampling."""
    def score(case):
        out = cycle(**case)
        audit = out.get("slit",{}).get("residual",{})
        p = audit.get("receiver",{}).get("projection",{})
        if "signed_lower" not in p:
            raise ValueError("need resolved pilot with residual projection")
        bounds = out["slit"]["receiver"].get("conditional_N")
        if joint and (not bounds or out["status"]!="bounded"):
            raise ValueError("joint pilot needs conditional force bounds")
        return p["signed_lower"],-bounds[1] if joint else 0.
    initial = score(pilot)
    keys = frames(pilot)
    costs,force = {},{}
    for key in keys:
        trial = deepcopy(pilot)
        frame = frames(trial)[key]
        n = frame["events_per_unit"]
        frame["events_per_unit"] *= 4
        frame["counts"] = [[4*v for v in pair] for pair in frame["counts"]]
        residual,negative = score(trial)
        costs[key] = 2*sqrt(n)*max(0.,residual-initial[0])
        force[key] = 2*sqrt(n)*max(0.,negative-initial[1])
    return initial,costs,force


def design(pilot, budget, minimum, maximum):
    """Plan equal-rate exposures for discrepancy alone."""
    initial,costs,_ = _sensitivity(pilot)
    plan = allocate(costs.values(),budget,minimum,maximum)
    return dict(signed_lower=initial[0],coefficients=costs,exposure=dict(zip(costs,plan)))


def minimax(first, second, reference, rates, minimum, maximum):
    """Balance two inverse-root proxies relative to their reference values."""
    if (not reference or not len(first)==len(second)==len(reference)==len(rates)
            or any(not isfinite(v) or v<0 for v in [*first,*second])
            or any(not minimum<=n<=maximum or n<=0 for n in reference)):
        raise ValueError("invalid proxy vectors or reference scales")
    def noise(c,x):
        return sum(v/sqrt(n) for v,n in zip(c,x))
    a,b = noise(first,reference),noise(second,reference)
    if not a or not b:
        raise ValueError("both objectives need positive noise proxies")
    budget = sum(r*n for r,n in zip(rates,reference))
    lo,hi = 0.,1.
    best,dual = 1.,0.
    plan = list(reference)
    for _ in range(48):
        t = (lo+hi)/2
        c = [t*u/a+(1-t)*v/b for u,v in zip(first,second)]
        x = allocate(c,budget,minimum,maximum,rates=rates)
        one,two = noise(first,x)/a,noise(second,x)/b
        dual = max(dual,t*one+(1-t)*two)
        if max(one,two)<best:
            best,plan = max(one,two),x
        # The derivative of the minimum mixture cost is one - two.
        if one>two:
            lo = t
        else:
            hi = t
    return dict(exposure=plan,budget=budget,relative=[noise(first,plan)/a,noise(second,plan)/b],
                dual=dual)


def joint_design(pilot, reference, minimum, maximum):
    """Use pilot count rates and both discrepancy and fixed-force sensitivities."""
    initial,costs,force = _sensitivity(pilot,True)
    if set(reference)!=set(costs):
        raise ValueError("expected one reference exposure per frame")
    rates = {k:sum(map(sum,f["counts"]))/f["events_per_unit"] for k,f in frames(pilot).items()}
    out = minimax(list(costs.values()),list(force.values()),[reference[k] for k in costs],
                  list(rates.values()),minimum,maximum)
    out["exposure"] = dict(zip(costs,out["exposure"]))
    return dict(out,signed_lower=initial[0],upper_N=-initial[1],rates=rates,
                coefficients=costs,force_coefficients_N=force)


def mask_design(*,source,pilots,edges,order,half_deg,fraction,minimum,maximum):
    """Price three full-slit injections from a separate segmented pilot."""
    from math import radians
    from .slit_reference import _disk
    from .complex_gain import _real
    from .slit_polar import nodes
    nodes(order)
    if (not 2<=len(pilots)<=65 or not 2<=len(edges)<=257 or edges[0]!=-1 or edges[-1]!=1
            or any(_real(a)>=_real(b) for a,b in zip(edges,edges[1:]))
            or _real(fraction)<=0 or not 0<=_real(half_deg)<=90):
        raise ValueError("invalid segmented pilot, budget fraction or angular width")
    # Average 1, x and P2 in each bin. Sub-bin structure is omitted
    # only when estimating expected costs, never when bounding forces.
    masks = [(1.,(a+b)/2,(a*a+a*b+b*b-1)/2) for a,b in zip(edges,edges[1:])]
    rates = [0.]*3
    peaks = [0.]*3
    total = 0
    for row in pilots:
        for key in ("S1","S2"):
            frames = row[key]
            if len(frames)!=len(masks):
                raise ValueError("expected one pilot per bin")
            # Only point estimates enter planning, no risk claim.
            fields = [_disk(f,.05,source)[0] for f in frames]
            total += sum(sum(pair) for f in frames for pair in f["counts"])
            for j in range(3):
                value = sum(v*w[j] for v,w in zip(fields,masks))
                rate = 4*(1+abs(value)**2)
                rates[j] += rate
                peaks[j] = max(peaks[j],rate)
    v = radians(half_deg*order)
    costs = [w*sqrt(p) for w,p in zip((1.,v,v*v/3),peaks)]
    budget = total*fraction
    chosen = allocate(costs,budget,minimum,maximum,rates=rates)
    return dict(source=source,budget=budget,counts=total,rates=rates,coefficients=costs,
                equal=[budget/sum(rates)]*3,designed=chosen)
