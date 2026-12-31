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


def _network(power,links,max_updates):
    """Positive star elimination, with node -1 held at the bath temperature."""
    adjacency = {i:{} for i in range(-1,len(power))}
    def connect(i,j,g):
        lo,hi = adjacency[i].get(j,(0,0))
        adjacency[i][j] = adjacency[j][i] = (lo+g[0],hi+g[1])
    for i,j,g in links:
        connect(i,j,g)
    source = list(power)
    eliminated = []
    updates = 0
    while len(adjacency)>1:
        i = min((i for i in adjacency if i>=0),key=lambda j:len(adjacency[j]))
        edges = adjacency.pop(i)
        if not edges:
            raise ValueError("each thermal component needs a sink")
        updates += len(edges)*(len(edges)-1)//2
        if updates>max_updates:
            raise ValueError("thermal star update budget exceeded")
        totals = [fsum(g[t] for g in edges.values()) for t in (0,1)]
        if not totals[0]:
            raise ValueError("require positive conductances")
        constant = [pt._power(source[i][t]/totals[1-t]) for t in (0,1)]
        fractions = {}
        for j,g in edges.items():
            del adjacency[j][i]
            if j==-1:
                continue
            # g/sum(g) increases with g and decreases with every other edge.
            fractions[j] = [g[t]/fsum(v[t if j==k else 1-t] for k,v in edges.items())
                            for t in (0,1)]
            source[j] = [source[j][t]+fractions[j][t]*source[i][t] for t in (0,1)]
            for k,v in edges.items():
                if k<j:
                    connect(j,k,[fractions[j][t]*v[t] for t in (0,1)])
        eliminated.append((i,constant,fractions))
    result = [None]*len(power)
    for i,constant,fractions in reversed(eliminated):
        result[i] = [pt._power(constant[t]+fsum(f[t]*result[j][t] for j,f in fractions.items()))
                     for t in (0,1)]
    return result,updates


def _lateral(power,geometry,lookup,columns,lateral,max_updates,residual=None):
    """Layer-center finite volumes in neighboring, conformal optical patches."""
    links = []
    for name,depth in geometry.items():
        col = columns[name]
        if set(col)!={"area_m2","conductivity_W_mK","contacts_K_W","front_K_W","rear_K_W"}:
            raise ValueError("use center sources with lateral diffusion")
        area = pt._power(col["area_m2"])
        ks = col["conductivity_W_mK"]
        contacts = col["contacts_K_W"]
        if (not area or len(ks)!=len(depth) or len(contacts)!=len(depth)-1
                or any(not pt._power(k) for k in ks) or any(not a for a,_ in depth)):
            raise ValueError("give positive patch area, thicknesses and conductivities")
        half = [[d*5e-10/(area*k) for d in span] for k,span in zip(ks,depth)]
        for j,r in enumerate(contacts):
            g = [1/(half[j][t]+half[j+1][t]+pt._power(r)) for t in (1,0)]
            links.append((lookup[name,j],lookup[name,j+1],g))
        for j,side in ((0,"front_K_W"),(len(depth)-1,"rear_K_W")):
            if col[side] is not None:
                links.append((lookup[name,j],-1,[1/(r+pt._power(col[side])) for r in reversed(half[j])]))
    seen = set()
    features = []
    for edge in lateral:
        if set(edge)!={"devices","half_widths_m","length_m","contact_m2K_W"}:
            raise ValueError("give two neighbors and their common boundary geometry")
        a,b = edge["devices"]
        pair = frozenset((a,b))
        x,y = edge["half_widths_m"]
        length = edge["length_m"]
        if (len(pair)!=2 or pair in seen or not pair<=geometry.keys()
                or not all(pt._power(v) for v in (x,y,length))
                or len(geometry[a])!=len(geometry[b])):
            raise ValueError("link each neighboring pair once with matching layers")
        seen.add(pair)
        for j,(da,db) in enumerate(zip(geometry[a],geometry[b])):
            r = (x/columns[a]["conductivity_W_mK"][j]+y/columns[b]["conductivity_W_mK"][j]
                 +pt._power(edge["contact_m2K_W"]))
            g = [pt._power(length*1e-9*min(u,v)/r) for u,v in zip(da,db)]
            i,k = lookup[a,j],lookup[b,j]
            links.append((i,k,g))
            features.append((i,k,g,x+y))
    image,updates = _network(power,links,max_updates)
    error = {}
    if residual is not None:
        # For every admissible geometry, the inverse grounded conductance
        # matrix is nonnegative, so |G^-1 r| <= G^-1 |r|.
        bound,extra = _network([(0,w) for w in residual],links,max_updates-updates)
        updates += extra
        radii = [hi for lo,hi in bound]
        image = [[max(0,a-r),pt._power(b+r)] for (a,b),r in zip(image,radii)]
        error["spatial_error_K"] = radii
    edges = []
    for i,k,g,d in features:
        delta = [image[i][0]-image[k][1],image[i][1]-image[k][0]]
        flow = [v*h for v in delta for h in g]
        edges.append(dict(indices=[i,k],flow_W=[min(flow),max(flow)],
                          gradient_K_m=[-delta[1]/d,-delta[0]/d]))
    return image,dict(edges=edges,star_updates=updates,**error)


def _slice(name,stack,widths,info,depth_fractions):
    """Expand before warming, preserving the manufacturing coordinate."""
    if name not in depth_fractions:
        return name,stack,widths,info
    groups = depth_fractions[name]
    if len(groups)!=len(stack["layers"]):
        raise ValueError("supply depth fractions for every original layer")
    layers,errors = [],[]
    substrate = info.get("substrate_index")
    for j,(layer,(dd,dn),fractions) in enumerate(zip(stack["layers"],widths,groups)):
        if (not fractions or any(not pt._power(v) for v in fractions)
                or abs(fsum(fractions)-1)>1e-12):
            raise ValueError("positive depth fractions must sum to one")
        if j==substrate:
            if "matched" in info and len(fractions)>1:
                raise ValueError("keep the matched propagation segment whole")
            info = dict(info,substrate_index=len(layers))
        total = fsum(fractions)
        for value in fractions:
            fraction = value/total
            layers.append(dict(layer,thickness_nm=layer["thickness_nm"]*fraction))
            errors.append((dd*fraction,dn))
    return name,dict(stack,layers=layers),errors,info


def _cell(run,data,cell,box,paths,laws,matrix,steps,columns,vertices,lateral,max_updates,depth_fractions,residual):
    states = pt._states(data,cell)
    devices = [{f["converters"][0]["device"]:f for f in films} for _,films in states]
    selected = devices[0]
    indices = data["materials"][cell["model"]]["indices"]
    cold = list(pf._stacks(data["system"],indices,cell["point"],selected,box,data.get("phase_states",[{}])[0].get("one_way_rad")))
    if depth_fractions is not None:
        if not depth_fractions or not depth_fractions.keys()<=selected.keys():
            raise ValueError("subdivide selected devices only")
        cold = [_slice(*item,depth_fractions) for item in cold]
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
                if matched:
                    matched = [info["substrate_index"],*matched[1:]]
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
            elif lateral is not None:
                image,result["diffusion"] = _lateral(power,geometry,lookup,columns,lateral,max_updates,residual)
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
          illumination_vertices=None,lateral=None,max_star_updates=100000,depth_fractions=None,
          spatial_residual_W=None):
    """Enclose every fixed point in the specified rise box, testing initial invariance."""
    data = bundle["data"]
    n = len(layers)
    if lateral is not None and (not lateral or columns is None or type(max_star_updates) is not int or max_star_updates<1):
        raise ValueError("give thermal columns, adjacent patches and positive update budget")
    if spatial_residual_W is not None:
        if lateral is None or len(spatial_residual_W)!=n:
            raise ValueError("give a lateral grid and one spatial residual bound per thermal node")
        for value in spatial_residual_W:
            pt._power(value)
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
    if depth_fractions is not None:
        settings.update(depth_fractions=depth_fractions)
    if lateral is not None:
        settings.update(lateral=lateral,max_star_updates=max_star_updates)
        if spatial_residual_W is not None:
            settings.update(spatial_residual_W=spatial_residual_W)
    if illumination_vertices is not None:
        settings.update(illumination_vertices=illumination_vertices)
    base = data["base"]
    models = {m["id"]:m for m in base["models"]}
    cells,reports = [],[]
    with session() as run:
        for cell in data["cells"]:
            box = models[cell["model"]]["process_boxes"][cell["index"]]
            try:
                updated,report = _cell(run,data,cell,box,paths,layers,response_K_W,steps,columns,
                                       illumination_vertices,lateral,max_star_updates,depth_fractions,spatial_residual_W)
            except pt._UnresolvedReturn as exc:
                updated = None
                report = dict(model=cell["model"],index=cell["index"],status="unresolved",reason=str(exc))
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
