"""Conserve each material total while minimizing a linearized optical cost."""
from collections import defaultdict
from math import isfinite
from fractions import Fraction


def redistribute(layers, slopes, quantum_nm, max_ticks, moves):
    """Exchange at most moves ticks per material, at most max_ticks per site."""
    grid = _grid(layers,quantum_nm,max_ticks,moves)
    delta = _allocate(grid,slopes,moves)
    return dict(layers=_apply(grid,layers,delta),delta_ticks=delta,
                predicted_change=sum(d*s*quantum_nm for d,s in zip(delta,slopes)))


def _grid(layers,quantum_nm,max_ticks,moves):
    """Prepare exact tick limits once per physical starting stack."""
    if (not layers or not isfinite(quantum_nm) or quantum_nm<=0 or
            any(type(v) is not int or v<0 for v in (max_ticks,moves))):
        raise ValueError("Invalid thickness redistribution controls")
    tick = Fraction(str(quantum_nm))
    groups = defaultdict(list)
    capacity,depths = [],[]
    for i,layer in enumerate(layers):
        d = layer["thickness_nm"]
        lo,hi = layer["bounds_nm"]
        key = layer["material_id"]
        if (not isinstance(key,str) or not key.strip() or not all(map(isfinite,(lo,d,hi)))
                or not 0<=lo<=d<=hi or Fraction(str(d))%tick!=0):
            raise ValueError("Require identified materials and a feasible starting tick grid")
        groups[key].append(i)
        a,x,b = (Fraction(str(v)) for v in (lo,d,hi))
        depths.append(x)
        capacity.append([min(max_ticks,(x-a)//tick),min(max_ticks,(b-x)//tick)])
    return tick,groups,capacity,depths


def _allocate(grid,slopes,moves):
    _,groups,limits,_ = grid
    if len(slopes)!=len(limits) or not all(map(isfinite,slopes)):
        raise ValueError("Invalid thickness slopes")
    # Each mixture has its own independent material budget.
    capacity = [pair.copy() for pair in limits]
    delta = [0]*len(limits)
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
    return delta


def _apply(grid,layers,delta):
    tick,_,_,depths = grid
    trial = [dict(l,thickness_nm=float(d+v*tick)) for l,d,v in zip(layers,depths,delta)]
    if not all(l["bounds_nm"][0]<=l["thickness_nm"]<=l["bounds_nm"][1] for l in trial):
        raise ValueError("Unresolved thickness rounding")
    return trial


def minimax(layers, scenarios, quantum_nm, max_ticks, moves, mixtures):
    """Bound the minimum worst linearized cost. All scenarios use the same units."""
    if not scenarios or not mixtures or any(
            len(s["slopes"])!=len(layers) or not isfinite(s["baseline"])
            or not all(map(isfinite,s["slopes"])) for s in scenarios):
        raise ValueError("Supply baseline and slopes for each scenario")
    grid = _grid(layers,quantum_nm,max_ticks,moves)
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
        ticks = _allocate(grid,gradient,moves)
        costs = [s["baseline"]+sum(v*t*quantum_nm for v,t in zip(s["slopes"],ticks))
                 for s in scenarios]
        if not all(map(isfinite,costs)):
            raise ValueError("Unresolved cost scale")
        # Each mixture minimum is a lower bound, each allocation an upper.
        value = sum(w*v for w,v in zip(weights,costs))
        if value>lower:
            lower,witness = value,weights
        if max(costs)<best["upper"]:
            best = dict(layers=_apply(grid,layers,ticks),delta_ticks=ticks,costs=costs,upper=max(costs))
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


def slit_floor(device, donor, recipient, amount_nm, *, lines=None, grid_tolerance=None, tolerance=1e-3, max_segments=32):
    """Enclose minimum fine-grid slit T while transferring a single material."""
    from . import session
    stack = device["stack"]
    layers = stack["layers"]
    if (device.get("task")!="walkoff" or "slit_layer_steps" in device or
            not all(type(i) is int and 0<=i<len(layers) for i in (donor,recipient)) or
            donor==recipient or not isfinite(amount_nm) or amount_nm<=0 or
            not isfinite(tolerance) or tolerance<=0 or type(max_segments) is not int or
            not 1<=max_segments<=128):
        raise ValueError("invalid transfer or subdivision budget")
    a,b = layers[donor], layers[recipient]
    if (a["n"]!=b["n"] or a.get("material_id")!=b.get("material_id")
            or amount_nm>a["thickness_nm"]):
        raise ValueError("expected same material and adequate donor thickness")
    for layer,change in ((a,-amount_nm),(b,amount_nm)):
        if "bounds_nm" in layer:
            lo,hi = layer["bounds_nm"]
            if not all(lo<=layer["thickness_nm"]+v<=hi for v in (0,change)):
                raise ValueError("transfer leaves fabrication limits")

    if grid_tolerance is not None and not (isfinite(grid_tolerance) and grid_tolerance>0):
        raise ValueError("expected a positive angular grid tolerance")
    channels = [stack]
    weights = [1.]
    if lines is not None:
        if not 1<=len(lines)<=12:
            raise ValueError("use 1–12 incoherent incident lines")
        channels,weights = [],[]
        for row in lines:
            if (set(row)!={"source","wavelength_nm","polarization","power_W"} or
                    not isinstance(row["source"],str) or not row["source"].strip() or
                    not isfinite(row["power_W"]) or row["power_W"]<=0):
                raise ValueError("each line needs provenance, wavelength, polarization and positive watts")
            channels.append(dict(stack,wavelength_nm=row["wavelength_nm"],
                                 polarization=row["polarization"]))
            weights.append(row["power_W"])
        total = sum(weights)
        if not isfinite(total):
            raise ValueError("unresolved power scale")
        weights = [p/total for p in weights]

    with session() as run:
        def evaluate(l,r):
            initial = list(layers)
            initial[donor] = dict(a,thickness_nm=a["thickness_nm"]-l)
            initial[recipient] = dict(b,thickness_nm=b["thickness_nm"]+l)
            step = dict(layer=donor,delta_nm=l-r,
                        partner=dict(layer=recipient,delta_nm=r-l))
            batch = [dict(device,stack=dict(channel,layers=initial),slit_layer_steps=[step])
                     for channel in channels]
            samples = [item["result"]["angular"] for item in run(batch)]
            left = sum(w*s["slit_T"] for w,s in zip(weights,samples))
            right = sum(w*s["slit_step_T"][0] for w,s in zip(weights,samples))
            errors = [s["step_error"][0] for s in samples]
            error = None if None in errors else sum(w*e for w,e in zip(weights,errors))
            gaps = [s["step_grid_gap"][0] for s in samples]
            gap = None if None in gaps else sum(w*g for w,g in zip(weights,gaps))
            upper = rank_segments(-left,[-right],[error])["upper"]
            return dict(range_nm=[l,r],endpoint_T=[left,right],step_error=error,grid_gap=gap,
                        lower_T=None if upper is None else -upper,
                        change=max(s["change"] for s in samples),
                        status="sampled" if all(s["status"]=="sampled" for s in samples) else "unresolved")

        leaves = [evaluate(0.,amount_nm)]
        while True:
            best,where = min((value,x) for leaf in leaves for value,x in
                             zip(leaf["endpoint_T"],leaf["range_nm"]))
            # Split the longest unresolved piece first, then the one
            # with the lowest possible transmission.
            def priority(leaf):
                l,r = leaf["range_nm"]
                value = leaf["lower_T"]
                return (0,l-r) if value is None else (1,value)
            worst = min(leaves,key=priority)
            floor = worst["lower_T"]
            resolved = floor is not None and best-floor<=tolerance
            gaps = [leaf["grid_gap"] for leaf in leaves]
            grid_gap = None if None in gaps else max(gaps)
            if grid_tolerance is not None and (grid_gap is None or grid_gap>grid_tolerance):
                resolved = False
                def grid_priority(v):
                    l,r = v["range_nm"]
                    return (1,r-l) if v["grid_gap"] is None else (0,v["grid_gap"])
                worst = max(leaves,key=grid_priority)
            if resolved or len(leaves)>=max_segments:
                break
            l,r = worst["range_nm"]
            m = (l+r)/2
            if not l<m<r:
                break
            leaves.remove(worst)
            leaves.extend([evaluate(l,m),evaluate(m,r)])
    sampled = all(v["status"]=="sampled" for v in leaves)
    return dict(status="bounded_grid" if resolved and sampled else "unresolved",
                minimum_T=[floor,best],witness_nm=where,
                grid_tolerance=grid_tolerance,grid_gap=grid_gap,
                segments=sorted(leaves,key=lambda v:v["range_nm"]),
                device=device,donor=donor,recipient=recipient,amount_nm=amount_nm,
                lines=lines,tolerance=tolerance,max_segments=max_segments)


def crossing_interval(start, stop, error):
    """Enclose all zeroes along a negative-to-positive continuous segment."""
    if not (isfinite(start) and isfinite(stop) and start<0<stop):
        raise ValueError("expected negative and positive endpoint costs")
    if error is None:
        return [0.,1.]
    if not isfinite(error) or error<0:
        raise ValueError("expected nonnegative finite chord allowance")
    # Normalize before evaluating the two quadratic envelopes. Each
    # has precisely one root in (0,1) by the endpoint signs and degree.
    scale = max(-start,stop,error)
    a,b,e = start/scale,stop/scale,error/scale
    def root(sign):
        l,r = 0.,1.
        for _ in range(48):
            x = (l+r)*.5
            if (1-x)*a+x*b+sign*4*e*x*(1-x)>0:
                r = x
            else:
                l = x
        return l,r
    return [root(1)[0],root(-1)[1]]
