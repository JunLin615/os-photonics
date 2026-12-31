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
