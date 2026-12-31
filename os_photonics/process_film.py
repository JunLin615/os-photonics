"""Convert isotropic film stacks to registered offline channels and layer loads."""
from cmath import exp
from math import fsum, pi, sqrt

from . import solve as kernel
from . import process_table as pt


def solve(*, device, source, stack, samples, distance_nm=(0,0)):
    """Sample both ports from front incidence coordinates, optionally drive each mode."""
    if "substrate_thickness_nm" not in stack:
        return _solve(kernel,device,source,stack,samples,distance_nm)
    layers = stack.get("layers",[])+stack.get("back_layers",[])
    flat,_,info = _plate(stack,layers,[])
    return dict(_solve(kernel,device,source,flat,samples,distance_nm),**info)


def _plate(stack,layers,widths,shift=0,radius=0):
    """Insert a coherent substrate without applying coating-scale errors to it."""
    if "substrate_thickness_nm" not in stack:
        return dict(stack,layers=layers),widths,{}
    allowed = {"incident_n","layers","substrate_n","substrate_thickness_nm",
               "back_layers","exit_n","coherence","alpha_power_m_inv"}
    if (set(stack)-allowed or stack.get("coherence")!=1
            or stack.get("alpha_power_m_inv",0)!=0):
        raise ValueError("phase export requires a coherent plate without separate power attenuation")
    at = len(stack.get("layers",[]))
    gap = dict(n=stack["substrate_n"],thickness_nm=stack["substrate_thickness_nm"]+shift)
    layers = layers[:at]+[gap]+layers[at:]
    widths = widths[:at]+[(radius,0)]+widths[at:]
    flat = dict(incident_n=stack.get("incident_n",1),layers=layers,substrate_n=stack.get("exit_n",1))
    return flat,widths,dict(substrate_index=at)


def _solve(run,device,source,stack,samples,distance_nm,widths=None,heat_basis=False):
    if (not samples or len(distance_nm)!=2 or set(stack)-{"incident_n","substrate_n","layers"}
            or any(set(layer)-{"n","thickness_nm"} for layer in stack.get("layers",[]))):
        raise ValueError("give bare film parameters, two plane distances and front samples")
    jobs = []
    for sample in samples:
        if set(sample)-{"launch"}!={"wavelength_nm","angle_deg"}:
            raise ValueError("give wavelength_nm, front angle_deg and optional launch")
        ray = dict(stack,wavelength_nm=sample["wavelength_nm"],angle_deg=sample["angle_deg"])
        jobs.extend([dict(ray,task="film",polarization="s"),
                     *(dict(ray,task="filmports",polarization=p) for p in "sp")])
    results = iter(run(jobs))
    converters = [dict(id=f"{device}.{side}.{q}",device=device,source=source,
                       quantity=q,side=side,kind="simulated",planes="film faces",samples=[])
                  for side in ("front","rear") for q in "RT"]
    drivers = []
    errors = []
    media = []
    for sample in samples:
        film,s,p = (next(results)["result"] for _ in range(3))
        indices = film["indices"][0],film["indices"][-1]
        h = s["kx_over_k0"]
        for k,channel in enumerate(converters):
            i = k//2
            j = i if channel["quantity"]=="R" else 1-i
            # In p = k cross s the tangential component reverses on reflection.
            pp = [(-v if i==j else v) for v in p["S"][j][i]]
            ref = dict(n=indices[i][0],tangent_n=h,distance_nm=distance_nm[i])
            angle = s["rear_angle_deg"] if i else sample["angle_deg"]
            channel["samples"].append(dict(wavelength_nm=sample["wavelength_nm"],angle_deg=angle,
                reference=ref,matrix=[[s["S"][j][i],[0,0]],[[0,0],pp]]))
        if widths is not None:
            from ._film_box import radii
            media.append((film["indices"],h))
            errors.append(radii(film["indices"],h,sample["wavelength_nm"],stack["layers"],
                                widths,[c["samples"][-1] for c in converters]))
        if "launch" in sample:
            if not {"jones","power_W"}<=set(sample["launch"])<={
                    "jones","power_W","counter_jones","coherence"}:
                raise ValueError("give a Jones launch from the front plane")
            ray = dict(wavelength_nm=sample["wavelength_nm"],angle_deg=sample["angle_deg"],
                       polarization="jones")
            path = dict(sample["launch"],steps=[dict(channel=converters[0]["id"],ray=ray)],absorb=True)
            drivers.append(dict(id=str(len(converters[0]["samples"])-1),
                                limits_W=[0,path["power_W"]],paths=[path]))
    # Use the actual offline validator and joint passivity test before export.
    base = pt.pack(dict(id=device,source=source,stacks=[],rows=[]),
                   [dict(ranges=[[]])],True,"feasible",source,"simulated")
    table = pt.attach(table=base,converters=converters)
    loads = []
    if drivers:
        bounds = pt.read(table=table,rows=drivers)["channels"]
        calls = []
        batches = []
        for row in drivers:
            i = int(row["id"])
            refs = [c["samples"][i]["reference"] for c in converters[::2]]
            jobs,weights = _illumination(stack,row["paths"][0],refs)
            calls.extend(jobs)
            batches.append((i,jobs,weights,row["paths"][0]["power_W"]))
        results = iter(run(calls))
        for (i,jobs,weights,total),channel in zip(batches,bounds):
            powers = [next(results)["result"]["layer_W_m"] for _ in weights]
            layers = [fsum(w*a for w,a in zip(weights,column)) for column in zip(*powers)]
            span = channel["predicted_W"]
            loads.append(dict(sample_index=i,layer_W=layers,absorbed_W=fsum(layers),offline_W=span,
                              balance_W=[x-fsum(layers) for x in span]))
            if widths is not None:
                from ._film_box import heat
                loads[-1]["layer_ranges_W"] = heat(*media[i],stack["layers"],widths,
                                                    jobs,weights,powers,total)
    export = {}
    if heat_basis:
        export["heat_basis"] = _basis(run,stack,samples,converters,media,widths)
    return dict(status="computed",source=source,kind="simulated",stack=stack,samples=samples,
                converters=converters,loads=loads,**export,**(dict(process_radii=errors) if errors else {}))


def _illumination(stack,path,refs):
    ray = path["steps"][0]["ray"]
    wave = ray["wavelength_nm"]
    phases = [exp(2j*pi*r["distance_nm"]*sqrt(r["n"]**2-r["tangent_n"]**2)/wave)
              for r in refs]
    jobs,weights = [],[]
    for weight,mode in pt._modes(path):
        for j,pol in enumerate("sp"):
            incident = []
            for side,key in enumerate(("jones","counter_jones")):
                z = phases[side]*complex(*mode[key][j]) if key in mode else 0j
                if pol=="p" and not side:
                    z = -z
                incident.append([z.real,z.imag])
            jobs.append(dict(stack,task="filmports",wavelength_nm=wave,angle_deg=ray["angle_deg"],
                             polarization=pol,incident=incident))
            weights.append(weight*path["power_W"])
    return jobs,weights


def _basis(run,stack,samples,converters,media,widths):
    """Four probes per polarization determine each Hermitian layer form."""
    from ._film_box import heat
    result = []
    u = sqrt(.5)
    for i,sample in enumerate(samples):
        refs = [c["samples"][i]["reference"] for c in converters[::2]]
        jobs = []
        for p in (0,1):
            for a,b in ((1,0),(0,1),(u,u),(u,1j*u)):
                def vector(z):
                    pair = [z.real,z.imag]
                    return [[0,0],pair] if p else [pair,[0,0]]
                path = dict(jones=vector(a),counter_jones=vector(b),power_W=1,
                            steps=[dict(ray=sample)])
                jobs.append(_illumination(stack,path,refs)[0][p])
        probes = []
        for job,out in zip(jobs,run(jobs)):
            values = out["result"]["layer_W_m"]
            spans = heat(*media[i],stack["layers"],widths,[job],[1],[values],1)
            probes.append(dict(center=values,ranges=spans))
        result.append(probes)
    return result


def _shift(n,error,axes):
    if not error:
        return n
    factor = axes[error["axis"]]
    dn,dk = (factor*error.get(key,0) for key in ("delta_n","delta_k"))
    if isinstance(n,dict):
        if "model" in n or "samples" not in n:
            raise ValueError("use constants or tabulated indices for process shifts")
        return dict(n,samples=[[w,a+dn,b+dk] for w,a,b in n["samples"]])
    a,b = n if isinstance(n,list) else (n,0)
    return [a+dn,b+dk]


def _stacks(system,indices,point,selected,box):
    radius = [max(x-a,b-x) for x,(a,b) in zip(point,box)]
    start = 1+len(system["layer_radius_nm"])
    axes = {a["id"]:point[start+i] for i,a in enumerate(system.get("error_axes",[]))}
    axis_radius = {k:radius[start+i] for i,k in enumerate(axes)}
    start += len(axes)
    for d in system["stacks"]:
        offset = start
        start += len(d.get("layer_errors_nm",[]))
        if d["id"] not in selected:
            continue
        stack = d["stack"]
        if "substrate_thickness_nm" not in stack and set(stack)-{"layers","incident_n","substrate_n"}:
            raise ValueError("use front coatings between two transparent half spaces")
        layers = []
        widths = []
        for i,layer in enumerate(stack["layers"]+stack.get("back_layers",[])):
            axis = d["axes"][i]
            dd = layer["thickness_nm"]*radius[0]
            thickness = layer["thickness_nm"]*point[0]
            if axis is not None:
                dd += radius[axis+1]
                thickness += point[axis+1]
            if "layer_errors_nm" in d:
                dd += radius[offset+i]
                thickness += point[offset+i]
            n = indices.get(layer.get("material_id"),layer.get("n"))
            error = d["index_errors"][i] if "index_errors" in d else None
            dn = (axis_radius[error["axis"]]*complex(error.get("delta_n",0),error.get("delta_k",0))
                  if error else 0)
            widths.append((dd,dn))
            layers.append(dict(thickness_nm=thickness,n=_shift(n,error,axes)))
        shift = spread = 0
        if "substrate_error" in d:
            gap = d["substrate_error"]
            shift = gap["delta_nm"]*axes[gap["axis"]]
            spread = abs(gap["delta_nm"])*axis_radius[gap["axis"]]
        yield d["id"],*_plate(stack,layers,widths,shift,spread)


def bind(*,study,system_id,films,max_samples=4096,enclose=False,conditioning=None):
    """Bind calibration evidence and simulated two-port films to fresh process cells."""
    from . import process_lots, session
    from copy import deepcopy
    study,films = deepcopy((study,films))
    systems = {s["id"]:s for s in study["systems"]}
    system = systems[system_id]
    selected = {f["device"]:f for f in films}
    if (type(enclose) is not bool or not system.get("export_process_boxes") or not films or len(selected)!=len(films)
            or not selected.keys()<={d["id"] for d in system["stacks"]}
            or any(set(f)-{"distance_nm","heat_basis"}!={"device","samples"} or not f["samples"]
                   or type(f.get("heat_basis",False)) is not bool or f.get("heat_basis") and not enclose
                   for f in films)
            or type(max_samples) is not int or max_samples<1):
        raise ValueError("export process boxes and give distinct system films, samples and a positive budget")
    result = process_lots.solve(**study)
    view = process_lots.posterior(result,stage=conditioning) if conditioning is not None else result
    base = next(s["table"]["data"] for s in view["systems"] if s["id"]==system_id)
    count = sum(len(m["process_boxes"]) for m in base["models"])
    if not count:
        raise ValueError("no retained material")
    if count*sum(len(f["samples"])*(9 if f.get("heat_basis") else 1) for f in films)>max_samples:
        raise ValueError("film sample budget exceeded")
    models = {m["id"]:m for m in study["models"]}
    evidence = {k:v for k,v in result.items() if k in (
        "raw_csv","meter_domains","protocol_sha256","models","transfer_standards")}
    data = dict(format="process-films-2" if enclose else "process-films-1",
                kind="simulated",system=system,base=base,
                study_sha256=pt._digest(study),evidence=evidence,materials=models,cells=[],
                shared_instruments=study.get("shared_instruments",[]))
    with session() as run:
        for m in base["models"]:
            for i,box in enumerate(m["process_boxes"]):
                point = [a+(b-a)/2 for a,b in box]
                outputs = []
                for name,stack,widths,info in _stacks(system,models[m["id"]]["indices"],point,selected,box):
                    f = selected[name]
                    film = _solve(run,name,system["source"],stack,f["samples"],
                                  f.get("distance_nm",(0,0)),widths if enclose else None,
                                  f.get("heat_basis",False))
                    outputs.append(dict(film,**info))
                data["cells"].append(dict(model=m["id"],index=i,point=point,films=outputs))
    return dict(data=data,sha256=pt._digest(data))


if __name__=="__main__":
    import json
    import sys
    request = json.load(sys.stdin)
    json.dump((bind if "study" in request else solve)(**request),sys.stdout,allow_nan=False)
