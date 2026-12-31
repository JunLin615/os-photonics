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


def _cell(run,data,cell,box,paths,laws,matrix,steps):
    selected = {f["converters"][0]["device"]:f for f in cell["films"]}
    indices = data["materials"][cell["model"]]["indices"]
    cold = list(pf._stacks(data["system"],indices,cell["point"],selected,box))
    keys = [(name,j) for name,stack,_,_ in cold for j in range(len(stack["layers"]))]
    lookup = {(a["device"],a["layer"]):i for i,a in enumerate(laws)}
    if set(lookup)!=set(keys) or len(lookup)!=len(laws):
        raise ValueError("map every exported layer exactly once")
    spans = [[0,a["max_rise_K"]] for a in laws]
    history = []
    for _ in range(steps):
        updated = dict(cell,films=[])
        for name,stack,widths,info in cold:
            film = selected[name]
            layers,spread = [],[]
            for j,(layer,width) in enumerate(zip(stack["layers"],widths)):
                k = lookup[name,j]
                warm,error = _warm(layer,width,laws[k],spans[k])
                layers.append(warm)
                spread.append(error)
            distances = [c["samples"][0]["reference"]["distance_nm"] for c in film["converters"][::2]]
            samples = [{k:v for k,v in s.items() if k!="launch"} for s in film["samples"]]
            hot = pf._solve(run,name,film["source"],dict(stack,layers=layers),samples,distances,spread,True)
            updated["films"].append(dict(hot,**info))
        result = pt._trace_cell(updated,paths)
        power = []
        for a in laws:
            loads = result["loads"].get(a["device"])
            power.append(loads["layer_ranges_W"][a["layer"]] if loads else [0,0])
        image = [[pt._power(fsum(k*q[i] for k,q in zip(row,power))) for i in (0,1)] for row in matrix]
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


def solve(*,bundle,paths,rows,layers,response_K_W,source,steps=4,max_samples=4096):
    """Enclose every fixed point in the specified rise box, testing initial invariance."""
    data = bundle["data"]
    n = len(layers)
    if ("thermal" in data or data["format"]!="process-films-2" or bundle["sha256"]!=pt._digest(data)
            or not isinstance(source,str) or not source.strip() or not n or not paths
            or not rows or any("paths" not in row for row in rows)
            or len(response_K_W)!=n or any(len(row)!=n for row in response_K_W)
            or type(steps) is not int or steps<1 or type(max_samples) is not int or max_samples<1):
        raise ValueError("give continuous bundle, paths, path rows, sourced square thermal matrix and budgets")
    for law in layers:
        if (set(law)-{"dn_K_inv","dk_K_inv","expansion_K_inv"}!={"device","layer","max_rise_K"}
                or type(law["layer"]) is not int or not pt._power(law["max_rise_K"])):
            raise ValueError("name each layer and a positive temperature rise limit")
    for row in response_K_W:
        for k in row:
            pt._power(k)
    units = sum(len(f["samples"]) for c in data["cells"] for f in c["films"])*9*steps
    if units>max_samples:
        raise ValueError("thermal film sample budget exceeded")
    settings = dict(source=source,paths=paths,layers=layers,response_K_W=response_K_W,
                    cold_sha256=bundle["sha256"],steps=steps)
    base = data["base"]
    models = {m["id"]:m for m in base["models"]}
    cells,reports = [],[]
    with session() as run:
        for cell in data["cells"]:
            box = models[cell["model"]]["process_boxes"][cell["index"]]
            updated,report = _cell(run,data,cell,box,paths,layers,response_K_W,steps)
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
    export = dict(data=hot,sha256=pt._digest(hot))
    receiver = pt.replay(bundle=export,rows=rows)
    return dict(result,status="enclosed",bundle=export,receiver=receiver,acceptance=receiver["acceptance"])


if __name__=="__main__":
    import json
    import sys
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
