"""Steady thermal enclosures for selected Jones paths in each manufacturing cell."""
from math import fsum, isfinite

from . import process_table as pt, process_film as pf, session


def _warm(layer,width,law,span):
    """Linear index shifts and multiplicative thermal expansion at fixed exterior planes."""
    lo,hi = span
    t = lo+(hi-lo)/2
    dt = max(t-lo,hi-t)
    alpha = law.get("expansion_K_inv",0)
    dn,dk = law.get("dn_K_inv",0),law.get("dk_K_inv",0)
    if (any(type(v) not in (float,int) or not isfinite(v) for v in (alpha,dn,dk))
            or 1+alpha*hi<=0):
        raise ValueError("use finite thermal slopes and positive thickness scale")
    d = layer["thickness_nm"]
    dd,e = width
    factor = 1+alpha*t
    radius = dd*factor+(d+dd)*abs(alpha)*dt
    err = complex(abs(e.real)+abs(dn)*dt,abs(e.imag)+abs(dk)*dt)
    shift = dict(axis="T",delta_n=dn,delta_k=dk) if dn or dk else None
    n = pf._shift(layer["n"],shift,{"T":t})
    return dict(n=n,thickness_nm=d*factor),(radius,err)


def _cell(run,data,cell,box,paths,laws,matrix,steps,columns,vertices):
    states = pt._states(data,cell)
    devices = [{f["converters"][0]["device"]:f for f in films} for _,films in states]
    selected = devices[0]
    indices = data["materials"][cell["model"]]["indices"]
    cold = list(pf._stacks(data["system"],indices,cell["point"],selected,box,data.get("phase_states",[{}])[0].get("one_way_rad")))
    keys = [(name,j) for name,stack,_,_ in cold for j in range(len(stack["layers"]))]
    lookup = {(a["device"],a["layer"]):i for i,a in enumerate(laws)}
    if set(lookup)!=set(keys) or len(lookup)!=len(laws):
        raise ValueError("map every exported layer exactly once")
    if columns is not None and set(columns)!=set(selected):
        raise ValueError("give one thermal column per device")
    spans = [[0,a["max_rise_K"]] for a in laws]
    history = []
    for _ in range(steps):
        outputs = [[] for _ in states]
        geometry = {}
        for name,stack,widths,info in cold:
            film = selected[name]
            layers,spread = [],[]
            for j,(layer,width) in enumerate(zip(stack["layers"],widths)):
                k = lookup[name,j]
                warm,error = _warm(layer,width,laws[k],spans[k])
                layers.append(warm)
                spread.append(error)
            geometry[name] = [[max(0,l["thickness_nm"]-e),l["thickness_nm"]+e]
                              for l,(e,_) in zip(layers,spread)]
            distances = [c["samples"][0]["reference"]["distance_nm"] for c in film["converters"][::2]]
            samples = [{k:v for k,v in s.items() if k!="launch"} for s in film["samples"]]
            for state,export in zip(devices,outputs):
                matched = state[name].get("matched")
                hot = pf._solve(run,name,film["source"],dict(stack,layers=layers),samples,
                                distances,spread,True,matched)
                export.append(dict(hot,**dict(info,matched=matched)) if matched else dict(hot,**info))
        updated = dict(cell,states=outputs) if "states" in cell else dict(cell,films=outputs[0])
        def evaluate(paths):
            result = pt._trace_cell(updated,paths,data)
            power = []
            for a in laws:
                loads = result["loads"].get(a["device"])
                power.append(loads["layer_ranges_W"][a["layer"]] if loads else [0,0])
            if columns is None:
                image = [[pt._power(fsum(k*q[i] for k,q in zip(row,power))) for i in (0,1)] for row in matrix]
            else:
                from ._process_column import rise
                image = [None]*len(laws)
                for name,depth in geometry.items():
                    order = [lookup[name,i] for i in range(len(depth))]
                    bounds = rise(thickness_nm=depth,power_W=[power[i] for i in order],**columns[name])
                    for i,span in zip(order,bounds):
                        image[i] = span
            return result,image

        if vertices is None:
            result,image = evaluate(paths)
        else:
            traces,images = zip(*(evaluate(v) for v in vertices))
            result = dict(model=cell["model"],index=cell["index"],vertices=list(traces))
            image = [[min(a for a,b in spans),max(b for a,b in spans)]
                     for spans in zip(*images)]
        history.append(dict(rise_K=spans,image_K=image))
        if len(history)==1 and any(b>v for (_,b),(_,v) in zip(image,spans)):
            return None,dict(result,history=history,status="unresolved")
        # Every fixed point in the initial domain survives intersection.
        tighter = [[max(a,u),min(b,v)] for (a,b),(u,v) in zip(image,spans)]
        if any(a>b for a,b in tighter):
            return None,dict(result,history=history,status="unresolved")
        if tighter==spans:
            break
        spans = tighter
    updated["thermal_history"] = history
    return updated,dict(result,history=history,status="enclosed")


def solve(*,bundle,rows,layers,source,paths=None,response_K_W=None,columns=None,steps=4,max_samples=4096,
          illumination_vertices=None):
    """Enclose every fixed point in the specified rise box, testing initial invariance."""
    data = bundle["data"]
    n = len(layers)
    if illumination_vertices is not None:
        if (paths is not None or not illumination_vertices or not all(illumination_vertices)
                or len(illumination_vertices)!=len(rows)):
            raise ValueError("supply heating and detector lists at each vertex instead of paths")
        detectors = [r for vertex in rows for r in vertex]
    else:
        detectors = rows
    if ("thermal" in data or data["format"] not in ("process-films-2","process-films-3") or bundle["sha256"]!=pt._digest(data)
            or not isinstance(source,str) or not source.strip() or not n or not (paths or illumination_vertices)
            or not rows or any("paths" not in row for row in detectors)
            or (response_K_W is None)==(columns is None)
            or response_K_W is not None and (len(response_K_W)!=n or any(len(row)!=n for row in response_K_W))
            or type(steps) is not int or steps<1 or type(max_samples) is not int or max_samples<1):
        raise ValueError("give continuous bundle, paths, path rows, sourced thermal model and budgets")
    for law in layers:
        if (set(law)-{"dn_K_inv","dk_K_inv","expansion_K_inv"}!={"device","layer","max_rise_K"}
                or type(law["layer"]) is not int or not pt._power(law["max_rise_K"])):
            raise ValueError("name each layer and a positive temperature rise limit")
    for row in response_K_W or []:
        for k in row:
            pt._power(k)
    units = sum(len(f["samples"]) for c in data["cells"] for _,state in pt._states(data,c) for f in state)*9*steps
    if units>max_samples:
        raise ValueError("thermal film sample budget exceeded")
    settings = dict(source=source,paths=paths,layers=layers,response_K_W=response_K_W,
                    cold_sha256=bundle["sha256"],steps=steps,columns=columns)
    if illumination_vertices is not None:
        settings.update(illumination_vertices=illumination_vertices)
    base = data["base"]
    models = {m["id"]:m for m in base["models"]}
    cells,reports = [],[]
    with session() as run:
        for cell in data["cells"]:
            box = models[cell["model"]]["process_boxes"][cell["index"]]
            updated,report = _cell(run,data,cell,box,paths,layers,response_K_W,steps,columns,illumination_vertices)
            reports.append(report)
            if updated:
                cells.append(updated)
    result = dict(kind="simulated",thermal=settings,cells=reports,transfer=base["transfer"],
                  **({"conditioning":base["conditioning"]} if "conditioning" in base else {}))
    if len(cells)!=len(reports):
        return dict(result,status="unresolved",acceptance="unresolved")
    # Cold power-only channels must never leak into the hot replay.
    empty = [dict(m,ranges=[[] for _ in m["process_boxes"]]) for m in base["models"]]
    hot = dict(data,cells=cells,base=dict(base,domain=[],models=empty),thermal=settings)
    from copy import deepcopy
    export = dict(data=deepcopy(hot),sha256=pt._digest(hot))
    receiver = (pt.mixture if illumination_vertices is not None else pt.replay)(bundle=export,rows=rows)
    return dict(result,status="enclosed",bundle=export,receiver=receiver,acceptance=receiver["acceptance"])


if __name__=="__main__":
    import json
    import sys
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
