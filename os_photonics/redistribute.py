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
