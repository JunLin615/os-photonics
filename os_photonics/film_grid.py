"""Bound robust counts and minimum thickness on a finite deposition grid."""
from collections import deque
from math import prod

from .film_accept import check
from .finite_aperture import _number


def solve(*, source, stack, ticks_nm, groups, bands, max_boxes):
    """Each group selects a common nominal thickness from a sorted list."""
    layers = stack["layers"] + stack.get("back_layers",[])
    if (not source.strip() or not layers or len(groups)!=len(layers)
            or set(groups)!=set(ticks_nm) or not all(k.strip() for k in groups)
            or type(max_boxes)!=int or max_boxes<1
            or not bands or len({b["id"] for b in bands})!=len(bands)):
        raise ValueError("supply a source, one group per layer, unique bands and positive budget")
    for choices in ticks_nm.values():
        if (not choices or not all(_number(d) and d>0 for d in choices) or
                any(a>=b for a,b in zip(choices,choices[1:]))):
            raise ValueError("use strictly increasing positive thickness choices")
    if any("thickness_nm" in layer for layer in layers):
        raise ValueError("specify nominal thickness only by group")
    for layer in layers:
        lo,hi = layer["bounds_nm"]
        if not all(map(_number,[lo,hi])) or not 0<=lo<=hi:
            raise ValueError("invalid manufacturing bounds")
    # Process ranges must be ordered before testing manufacturing limits.
    for band in bands:
        if band["quantity"] not in ("R","T","A"):
            raise ValueError("use power bands")
        scale = band.get("scale_range",[1.,1.])
        errors = band.get("layer_errors_nm",[[0.,0.]]*len(layers))
        if (len(scale)!=2 or not all(map(_number,scale)) or not 0<scale[0]<=scale[1]
                or len(errors)!=len(layers)
                or any(len(e)!=2 or not all(map(_number,e)) or e[0]>e[1] for e in errors)):
            raise ValueError("invalid process ranges")

    def make(values):
        built = [dict(l,thickness_nm=d) for l,d in zip(layers,values)]
        n = len(stack["layers"])
        out = dict(stack,layers=built[:n])
        if "back_layers" in stack:
            out["back_layers"] = built[n:]
        return out

    # Reject unsupported optical inputs even if all designs violate
    # manufacturing bounds. These nominal evaluations never classify a box.
    validation = make([ticks_nm[k][0] for k in groups])
    for layer in validation["layers"]+validation.get("back_layers",[]):
        del layer["bounds_nm"]
    for band in bands:
        check(validation,**dict(band,scale_range=[1.,1.],layer_errors_nm=None))

    def classify(low,high):
        # A group box can contain off-grid thicknesses. Only a common
        # enclosure or a genuine singleton may settle its optical status.
        partial = False
        envelopes = []
        for band in bands:
            a,b = band.get("scale_range",[1.,1.])
            errors = band.get("layer_errors_nm",[[0.,0.]]*len(layers))
            spans = []
            for i,(layer,x,y,(u,v)) in enumerate(zip(layers,low,high,errors)):
                l,h = layer["bounds_nm"]
                if y*a+u<l or x*b+v>h:
                    return "fail",dict(reason="manufacturing",layer=i,band=band["id"])
                partial |= x*a+u<l or y*b+v>h
                spans.append([x*a+u,y*b+v])
            envelopes.append(spans)
        if partial:
            return "unresolved",dict(reason="mixed_manufacturing")
        singleton = low==high
        evidence = []
        for band,spans in zip(bands,envelopes):
            if singleton:
                result = check(make(low),**band)
                if result["status"]=="fail":
                    return "fail",dict(reason="optical_witness",check=result)
            else:
                # Enclose both process and nominal variation. A midpoint
                # failure here could be at an unattainable thickness.
                zero = make([0.]*len(low))
                options = dict(band,scale_range=[1.,1.],layer_errors_nm=spans)
                result = check(zero,**options)
                if result["status"]=="fail":
                    outer = check(zero,**dict(options,limits=[0.,1.]))["outer"]
                    l,h = band["limits"]
                    if outer is not None and (outer[1]<l or outer[0]>h):
                        return "fail",dict(reason="disjoint",band=band["id"],outer=outer)
                    return "unresolved",dict(reason="split")
            evidence.append(dict(id=band["id"],status=result["status"],outer=result["outer"]))
        return ("pass" if all(r["status"]=="pass" for r in evidence) else "unresolved",
                dict(reason="band_bounds",checks=evidence))

    todo = deque([{k:[0,len(v)-1] for k,v in ticks_nm.items()}])
    leaves = []
    visited = 0
    counts = {"unresolved":0, "fail":0, "pass":0}
    best = lower = None
    while todo:
        box = todo.popleft()
        low,high = [[ticks_nm[k][box[k][side]] for k in groups] for side in (0,1)]
        count = prod(j-i+1 for i,j in box.values())
        if visited>=max_boxes:
            status,info = "unresolved",dict(reason="budget")
        else:
            visited += 1
            status,info = classify(low,high)
            if status=="unresolved" and count>1:
                key = max(box,key=lambda k:ticks_nm[k][box[k][1]]-ticks_nm[k][box[k][0]])
                i,j = box[key]
                middle = (i+j)//2
                for interval in ([i,middle],[middle+1,j]):
                    todo.append({**box,key:interval})
                continue
        leaves.append(dict(indices=box,count=count,status=status,**info))
        counts[status] += count
        if status!="fail":
            cost = sum(low)
            if lower is None or cost<lower:
                lower = cost
            if status=="pass" and (best is None or cost<best["total_nm"]):
                best = dict(total_nm=cost,stack=make(low),leaf=len(leaves)-1)
    return dict(source=source,status="partial" if counts["unresolved"] else "classified",
                visited=visited,counts=counts,leaves=leaves,best=best,
                feasible_count=[counts["pass"],counts["pass"]+counts["unresolved"]],
                minimum_total_nm=[lower,best["total_nm"] if best else None])


def example():
    return dict(source="synthetic",stack=dict(substrate_n=1.5,layers=[
        dict(n=1.5**.5,bounds_nm=[50,200])]),groups=["AR"],
        ticks_nm=dict(AR=list(range(52,200,2))),max_boxes=160,
        bands=[dict(id=pol,range_nm=[590,610],angle_deg=0,angle_range_deg=[0,5],
                    polarization=pol,quantity="R",limits=[0,.003],scale_range=[.995,1.005],
                    layer_errors_nm=[[-.1,.1]],max_intervals=32) for pol in ("s","p")])


def _path(keys, split, change_cost, flip_cost, transitions, max_flips):
    """Minimize directed setup changes along two substrate-outward chains."""
    chains = (range(split-1,-1,-1),range(split,len(keys)))
    # A prefix's future depends only on progress, last face and remaining flips.
    states = {(0,None,0):(0,[])}
    for depth in range(len(keys)):
        following = {}
        for (front,last,flips),(cost,path) in states.items():
            for side,pos in enumerate((front,depth-front)):
                switched = last is not None and last!=side
                count = flips+switched
                if count>max_flips or pos>=len(chains[side]):
                    continue
                index = chains[side][pos]
                charge = 0
                if path:
                    a,b = keys[path[-1]],keys[index]
                    charge = transitions.get(a,{}).get(b,0 if a==b else change_cost)
                    if charge is None:
                        continue
                state = (front+(side==0),side,count)
                value = cost+charge+(flip_cost if switched else 0)
                if state not in following or value<following[state][0]:
                    following[state] = value,path+[index]
        states = following
    if not states:
        return None
    (_,_,flips),(cost,path) = min(states.items(),key=lambda item:item[1])
    return dict(indices=path,flips=flips,cost=cost)


def recipes(*, source, substrate, catalog, sequences, ticks_nm, bands,
            cost_unit, change_cost, max_boxes, max_orders, deposition=None):
    """Enumerate material assignments and bound nominal process cost across both faces."""
    from itertools import product
    if (not cost_unit.strip() or not sequences or not catalog or
            type(max_orders)!=int or max_orders<1 or type(max_boxes)!=int or max_boxes<1 or
            not _number(change_cost) or change_cost<0 or {"layers","back_layers"} & substrate.keys()):
        raise ValueError("supply bare substrate, catalog, sequences, cost unit and budgets")
    for key, item in catalog.items():
        if (not key.strip() or set(item)!={"layer","setup","per_nm","per_layer"}
                or any(not _number(item[k]) or item[k]<0 for k in ("setup","per_nm","per_layer"))):
            raise ValueError("use named materials with nonnegative manufacturing costs")
    if deposition is not None:
        if set(deposition)!={"flip_cost","max_flips","transitions"}:
            raise ValueError("specify flip_cost, max_flips and directed transitions")
        flips = deposition["max_flips"]
        fee = deposition["flip_cost"]
        if type(flips)!=int or flips<0 or not _number(fee) or fee<0:
            raise ValueError("use a nonnegative flip budget and charge")
        for key,row in deposition["transitions"].items():
            if (key not in catalog or not set(row)<=catalog.keys() or
                    any(c is not None and (not _number(c) or c<0) for c in row.values())):
                raise ValueError("supply nonnegative or forbidden catalog transitions")
    plans = []
    total = 0
    used = set()
    for name, seq in sequences.items():
        slots = seq["front"]+seq.get("back",[])
        if not name.strip() or not slots or set(seq)-{"front","back"}:
            raise ValueError("use named sequences of front and optional back slots")
        for slot in slots:
            options = slot["materials"]
            used.add(slot["group"])
            if (set(slot)!={"materials","group"} or not isinstance(options,list)
                    or not options or len(set(options))!=len(options) or not set(options)<=catalog.keys()):
                raise ValueError("choose distinct catalog materials per slot")
        total += prod(len(s["materials"]) for s in slots)
        plans.append((name,seq,slots))
    if total>max_orders or total>max_boxes or used!=ticks_nm.keys():
        raise ValueError("cover all material orders with at least one box each and supply used grids")
    counts = dict(unresolved=0,fail=0,**{"pass":0})
    orders = []
    best = lower = None
    visited = 0
    for name,seq,slots in plans:
        groups = [slot["group"] for slot in slots]
        grids = {k:ticks_nm[k] for k in dict.fromkeys(groups)}
        n = len(seq["front"])
        for keys in product(*(s["materials"] for s in slots)):
            layers = [catalog[k]["layer"] for k in keys]
            stack = dict(substrate,layers=layers[:n])
            if "back" in seq:
                stack["back_layers"] = layers[n:]
            # Share remaining evaluations across all unvisited orders.
            budget = (max_boxes-visited)//(total-len(orders))
            report = solve(source=source,stack=stack,groups=groups,ticks_nm=grids,
                           bands=bands,max_boxes=budget)
            visited += report["visited"]
            changes = sum(a!=b for a,b in zip(keys,keys[1:]))
            path = None
            if deposition is not None:
                path = _path(keys,n,change_cost,**deposition)
                if path is None:
                    counts["fail"] += sum(report["counts"].values())
                    orders.append(dict(sequence=name,materials=list(keys),fixed_cost=None,
                                       groups=groups,grid=report,deposition=None))
                    continue
            for status,count in report["counts"].items():
                counts[status] += count
            fixed = (sum(catalog[k]["setup"] for k in dict.fromkeys(keys))
                     +sum(catalog[k]["per_layer"] for k in keys)+(path["cost"] if path else changes*change_cost))
            for i,leaf in enumerate(report["leaves"]):
                ds = [grids[g][leaf["indices"][g][0]] for g in groups]
                cost = fixed+sum(catalog[k]["per_nm"]*d for k,d in zip(keys,ds))
                leaf["minimum_cost"] = cost
                if leaf["status"]=="fail":
                    continue
                lower = cost if lower is None else min(lower,cost)
                if leaf["status"]=="pass" and (best is None or cost<best["cost"]):
                    built = [dict(layer,thickness_nm=d) for layer,d in zip(layers,ds)]
                    design = dict(stack,layers=built[:n])
                    if "back" in seq:
                        design["back_layers"] = built[n:]
                    best = dict(order=len(orders),leaf=i,cost=cost,stack=design)
            orders.append(dict(sequence=name,materials=list(keys),fixed_cost=fixed,
                               groups=groups,grid=report))
            if path:
                orders[-1]["deposition"] = path
    return dict(source=source,cost_unit=cost_unit,orders=orders,best=best,visited=visited,
                counts=counts,status="partial" if counts["unresolved"] else "classified",
                minimum_cost=[lower,best["cost"] if best else None],
                feasible_count=[counts["pass"],counts["pass"]+counts["unresolved"]])


def recipe_example():
    slot = dict(materials=["L","H"],group="d")
    return dict(source="synthetic",substrate=dict(substrate_n=1.5),
        catalog=dict(L=dict(layer=dict(n=1.5**.5,bounds_nm=[30,140]),setup=4,per_layer=1,per_nm=.05),
                     H=dict(layer=dict(n=1.8,bounds_nm=[30,140]),setup=2,per_layer=1,per_nm=.02)),
        sequences=dict(single=dict(front=[slot]),pair=dict(front=[slot,slot])),
        ticks_nm=dict(d=[60,85,120]),cost_unit="synthetic credits",change_cost=2,
        max_boxes=30,max_orders=6,bands=[dict(id="AR",range_nm=[595,605],angle_deg=0,
            polarization="s",quantity="R",limits=[0,.015],max_intervals=16)])


def route_example():
    job = recipe_example()
    low,high = [dict(group="d",materials=[k]) for k in ("L","H")]
    job.update(substrate=dict(substrate_n=1.5,substrate_thickness_nm=500,coherence=1.),
               sequences=dict(plate=dict(front=[high,low],back=[low,high])),
               deposition=dict(flip_cost=.25,max_flips=3,transitions={"H":{"L":None}}))
    job["bands"][0]["limits"] = [0,1]
    return job
