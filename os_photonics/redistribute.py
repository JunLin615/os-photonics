"""Conserve each material total while minimizing a linearized optical cost."""
from collections import defaultdict
from math import isfinite
from fractions import Fraction


def redistribute(layers, slopes, quantum_nm, max_ticks, moves):
    """Exchange at most moves ticks per material, at most max_ticks per site."""
    if (not layers or len(slopes)!=len(layers) or not all(map(isfinite,slopes))
            or not isfinite(quantum_nm) or quantum_nm<=0 or
            any(type(v) is not int or v<0 for v in (max_ticks,moves))):
        raise ValueError("Invalid thickness redistribution controls")
    tick = Fraction(str(quantum_nm))
    groups = defaultdict(list)
    capacity = []
    for i,layer in enumerate(layers):
        d = layer["thickness_nm"]
        lo,hi = layer["bounds_nm"]
        key = layer["material_id"]
        if (not isinstance(key,str) or not key.strip() or not all(map(isfinite,(lo,d,hi)))
                or not 0<=lo<=d<=hi or Fraction(str(d))%tick!=0):
            raise ValueError("Require identified materials and a feasible starting tick grid")
        groups[key].append(i)
        a,x,b = (Fraction(str(v)) for v in (lo,d,hi))
        capacity.append([min(max_ticks,(x-a)//tick),min(max_ticks,(b-x)//tick)])
    delta = [0]*len(layers)
    for ids in groups.values():
        ranked = sorted(ids,key=slopes.__getitem__)
        # Remove at the largest slope and add at the smallest.
        first,last,remaining = 0,len(ids)-1,moves
        while first<last and remaining:
            a,b = ranked[first],ranked[last]
            if slopes[a]>=slopes[b]:
                break
            count = min(remaining,capacity[a][1],capacity[b][0])
            delta[a] += count
            delta[b] -= count
            remaining -= count
            capacity[a][1] -= count
            capacity[b][0] -= count
            if not capacity[a][1]:
                first += 1
            if not capacity[b][0]:
                last -= 1
    trial = [dict(l,thickness_nm=float(Fraction(str(l["thickness_nm"]))+v*tick)) for l,v in zip(layers,delta)]
    if not all(l["bounds_nm"][0]<=l["thickness_nm"]<=l["bounds_nm"][1] for l in trial):
        raise ValueError("Unresolved thickness rounding")
    return dict(layers=trial,delta_ticks=delta,
                predicted_change=sum(d*s*quantum_nm for d,s in zip(delta,slopes)))


def minimax(layers, scenarios, quantum_nm, max_ticks, moves, mixtures):
    """Bound the minimum worst linearized cost. All scenarios use the same units."""
    if not scenarios or not mixtures or any(
            len(s["slopes"])!=len(layers) or not isfinite(s["baseline"])
            or not all(map(isfinite,s["slopes"])) for s in scenarios):
        raise ValueError("Supply baseline and slopes for each scenario")
    initial = [s["baseline"] for s in scenarios]
    best = dict(layers=layers,delta_ticks=[0]*len(layers),costs=initial,upper=max(initial))
    lower = -float("inf")
    for mix in mixtures:
        if (len(mix)!=len(scenarios) or not all(isfinite(w) and w>=0 for w in mix)
                or not 0<sum(mix)<float("inf")):
            raise ValueError("Need nonnegative weights with positive finite sum")
        weights = [w/sum(mix) for w in mix]
        gradient = [sum(w*v for w,v in zip(weights,column))
                    for column in zip(*(s["slopes"] for s in scenarios))]
        result = redistribute(layers,gradient,quantum_nm,max_ticks,moves)
        ticks = result["delta_ticks"]
        costs = [s["baseline"]+sum(v*t*quantum_nm for v,t in zip(s["slopes"],ticks))
                 for s in scenarios]
        if not all(map(isfinite,costs)):
            raise ValueError("Unresolved cost scale")
        # Each mixture minimum is a lower bound, each allocation an upper.
        value = sum(w*v for w,v in zip(weights,costs))
        if value>lower:
            lower,witness = value,weights
        if max(costs)<best["upper"]:
            best = dict(layers=result["layers"],delta_ticks=ticks,costs=costs,upper=max(costs))
    return dict(**best,lower=lower,lower_weights=witness)


def rank_segments(baseline, endpoints, errors):
    """Enclose maxima with |f(u)-linear(u)| <= 4*error*u*(1-u), 0 <= u <= 1."""
    if not endpoints or len(endpoints) != len(errors) or not all(
            isfinite(x) for x in [baseline, *endpoints]):
        raise ValueError("finite baseline and paired endpoints required")
    lower = max(baseline, *endpoints)
    bounds = []
    for value, error in zip(endpoints, errors):
        if error is None:
            bounds.append(None)
            continue
        if not isfinite(error) or error < 0:
            raise ValueError("invalid midpoint error bound")
        # Vertex above the better endpoint. A sufficiently steep chord
        # forces the maximum to occur at an endpoint despite curvature.
        peak = max(baseline, value)
        if error:
            ratio = abs(value-baseline)/error/4
            if ratio < 1:
                peak += error*(1-ratio)**2
        if not isfinite(peak):
            raise ValueError("unresolved segment scale")
        bounds.append(peak)
    possible = [j for j,v in enumerate(bounds) if v is None or v >= lower]
    return dict(lower=lower, upper=None if None in bounds else max(bounds),
                segment_upper=bounds, possible=possible)
