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
    return dict(_solve(kernel,device,source,flat,samples,distance_nm,plate=info.get("matched")),**info)


def _plate(stack,layers,widths,shift=0,radius=0,phase=None):
    """Insert a coherent substrate without applying coating-scale errors to it."""
    if "substrate_thickness_nm" not in stack:
        return dict(stack,layers=layers),widths,{}
    allowed = {"incident_n","layers","substrate_n","substrate_thickness_nm",
               "back_layers","exit_n","coherence","alpha_power_m_inv"}
    if set(stack)-allowed or (phase is None and stack.get("coherence")!=1):
        raise ValueError("phase export requires a coherent plate")
    at = len(stack.get("layers",[]))
    gap = dict(n=stack["substrate_n"],thickness_nm=stack["substrate_thickness_nm"]+shift)
    layers = layers[:at]+[gap]+layers[at:]
    widths = widths[:at]+[(radius,0)]+widths[at:]
    flat = dict(incident_n=stack.get("incident_n",1),layers=layers,substrate_n=stack.get("exit_n",1))
    alpha = pt._power(stack.get("alpha_power_m_inv",0))
    info = dict(substrate_index=at)
    if alpha or phase is not None:
        info["matched"] = [at,alpha,phase or 0]
    return flat,widths,info



def _coating_loss(index,q,d,wave,h,a,b):
    """Plane-wave dissipation integral with opposite entry references."""
    from math import expm1, exp, sin
    n,k = index
    if not k or not d:
        return 0
    kd = 2*pi*d/wave
    u,v = q.real*kd,q.imag*kd
    direct = -expm1(-2*v)/(2*v) if v else 1
    cross = exp(-v)*(sin(u)/u if u else 1)
    axial = h*h/abs(q)**2
    rem = direct-abs(cross)
    if max(abs(u),v)<.1:
        def series(x):
            return x*(1/6+x*(1/120+x*(1/5040+x*(1/362880+x/39916800))))
        rem = exp(-v)*(series(v*v)-series(-u*u))
    z = b if cross>=0 else -b
    intensity = (1+axial)*rem*(abs(a)**2+abs(b)**2)+abs(cross)*(abs(a+z)**2+axial*abs(a-z)**2)
    return 2*n*k*kd*intensity


def _matched(indices,h,wave,layers,widths,plate,p,incident=None):
    """Scattering disks or bilateral loss forms with a matched attenuation segment."""
    from ._film_box import _wave, _div, _mul, _side, _fields, _sum, _heat
    from math import expm1
    at,alpha,phase = plate[:3]
    phase_error = plate[3] if widths is not None and len(plate)>3 else 0
    widths = widths or [(0,0)]*len(layers)
    for (n,k),(_,dn) in zip(indices[1:-1],widths):
        if n<=abs(dn.real) or k<abs(dn.imag):
            raise ValueError("require passive indices in all plate layers")
    n,k = indices[at+1]
    dd,dn = widths[at]
    if k or dn.imag or n-abs(dn)<=abs(h):
        raise ValueError("matched plate requires real propagating substrate")
    depth = [(v["thickness_nm"],w[0]) for v,w in zip(layers,widths)]
    d = depth[at][0]
    if d<=dd:
        raise ValueError("require positive plate thickness")
    errors = [0]+[abs(dn) for _,dn in widths]+[0]
    modes = [_wave(idx,h,e,p) for idx,e in zip(indices,errors)]
    q,y = modes[at+1]
    length,dl = _mul((d,dd),_div((n,abs(dn)),q))
    depth[at] = (d,dd,(exp(1j*phase-.5e-9*alpha*length),min(2,phase_error+min(1,.5e-9*alpha*dl))))
    if incident is None:
        return _side(modes,depth,wave)+_side(modes[::-1],depth[::-1],wave)
    x,b = (complex(*z) for z in incident)
    front = _fields(modes,depth,wave,x)
    rear = _fields(modes[::-1],depth[::-1],wave,b)[::-1]
    values,ranges = [],[]
    for j,(left,right) in enumerate(zip(front,rear)):
        pair = _sum(left[0],right[1]),_sum(left[1],right[0])
        if j==at:
            def loss(sign):
                factor = -expm1(-alpha*1e-9*max(0,length.real+sign*dl))
                return factor*max(0,y[0].real+sign*y[1])*fsum(max(0,abs(z)+sign*e)**2 for z,e in pair)
            center,lo,hi = loss(0),loss(-1),loss(1)
        else:
            qj = modes[j+1][0]
            axial = h if p else 0
            center = _coating_loss(indices[j+1],qj[0],depth[j][0],wave,axial,pair[0][0],pair[1][0])
            lo,hi = _heat(indices[j+1],widths[j][1],depth[j],qj,wave,axial,pair,center)
        values.append(center)
        ranges.append([lo,min(1,hi)])
    return dict(center=values,ranges=ranges)


def _plate_result(media,wave,stack,widths,plate,p,incident=None):
    args = (*media,wave,stack["layers"])
    try:
        return _matched(*args,widths,plate,p,incident)
    except ArithmeticError:
        center = _matched(*args,None,plate,p,incident)
        if incident is None:
            return [(z,2) for z,_ in center]
        return dict(center,ranges=[[0,1] for _ in center["center"]])


def _solve(run,device,source,stack,samples,distance_nm,widths=None,heat_basis=False,plate=None):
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
        media.append((film["indices"],h))
        if plate:
            radii_pair = []
            for pol,out in enumerate((s,p)):
                ports = _plate_result(media[-1],sample["wavelength_nm"],stack,widths,_sample_phases(plate,len(media)-1),pol)
                radii_pair.append([min(2,e) for _,e in ports])
                for k,(z,_) in enumerate(ports):
                    out["S"][(k//2)^(k%2)][k//2] = [z.real,z.imag]
            if widths is not None:
                errors.append(list(map(max,zip(*radii_pair))))
        for k,channel in enumerate(converters):
            i = k//2
            j = i if channel["quantity"]=="R" else 1-i
            # In p = k cross s the tangential component reverses on reflection.
            pp = [(-v if i==j else v) for v in p["S"][j][i]]
            ref = dict(n=indices[i][0],tangent_n=h,distance_nm=distance_nm[i])
            angle = s["rear_angle_deg"] if i else sample["angle_deg"]
            channel["samples"].append(dict(wavelength_nm=sample["wavelength_nm"],angle_deg=angle,
                reference=ref,matrix=[[s["S"][j][i],[0,0]],[[0,0],pp]]))
        if widths is not None and not plate:
            from ._film_box import radii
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
        results = iter(run(calls)) if not plate else None
        for (i,jobs,weights,total),channel in zip(batches,bounds):
            if plate:
                probes = [_plate_result(media[i],j["wavelength_nm"],stack,widths,_sample_phases(plate,i),
                                        j["polarization"]=="p",j["incident"]) for j in jobs]
                powers = [b["center"] for b in probes]
            else:
                powers = [next(results)["result"]["layer_W_m"] for _ in weights]
            layers = [fsum(w*a for w,a in zip(weights,column)) for column in zip(*powers)]
            span = channel["predicted_W"]
            loads.append(dict(sample_index=i,layer_W=layers,absorbed_W=fsum(layers),offline_W=span,
                              balance_W=[x-fsum(layers) for x in span]))
            if widths is not None and plate:
                loads[-1]["layer_ranges_W"] = [
                    [fsum(w*b["ranges"][k][t] for w,b in zip(weights,probes)) for t in (0,1)]
                    for k in range(len(layers))]
            elif widths is not None:
                from ._film_box import heat
                loads[-1]["layer_ranges_W"] = heat(*media[i],stack["layers"],widths,
                                                    jobs,weights,powers,total)
    export = {}
    if heat_basis:
        export["heat_basis"] = _basis(run,stack,samples,converters,media,widths,plate)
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


def _basis(run,stack,samples,converters,media,widths,plate):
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
        if plate:
            result.append([_plate_result(media[i],j["wavelength_nm"],stack,widths,_sample_phases(plate,i),
                                        j["polarization"]=="p",j["incident"]) for j in jobs])
            continue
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


def _stacks(system,indices,point,selected,box,phases=None):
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
        yield d["id"],*_plate(stack,layers,widths,shift,spread,(phases or {}).get(d["id"]))


def _quadrature(law,partial,budget):
    """Integrate mixtures of affine maps of shared independent uniforms."""
    from itertools import product
    from math import isfinite, prod, sin
    states = []
    moments = {name:[] for name in partial}
    for component in law:
        if set(component)!={"weight","one_way_rad","axes_rad","bins"} or not pt._power(component["weight"]):
            raise ValueError("give weighted uniform components")
        bins = component["bins"]
        offset = component["one_way_rad"]
        axes = component["axes_rad"]
        if (not bins or len(axes)!=len(bins) or any(type(n) is not int or n<1 for n in bins)
                or any(set(row)!=set(partial) or any(type(x) not in (int,float) or not isfinite(x)
                       for x in row.values()) for row in [offset,*axes])):
            raise ValueError("give phase offsets and signed axes on every partial plate with positive bin counts")
        count = prod(bins)
        if len(states)+count>budget:
            raise ValueError("film sample budget exceeded")
        weight = component["weight"]
        radii = {}
        for name in partial:
            widths = [a[name] for a in axes]
            moment = exp(2j*offset[name])*prod(sin(2*w)/(2*w) for w in widths if w)
            moments[name].append(weight*moment)
            radius = fsum(abs(w)/n for w,n in zip(widths,bins))
            radii[name] = 2*sin(min(pi,radius)/2)
        for index in product(*(range(n) for n in bins)):
            point = [(2*i+1)/n-1 for i,n in zip(index,bins)]
            phase = {name:offset[name]+fsum(x*a[name] for x,a in zip(point,axes)) for name in partial}
            states.append(dict(weight=weight/count,one_way_rad=phase,chord_radius=radii))
    total = fsum(c["weight"] for c in law)
    if not states or any(not pt._power(s["weight"]) for s in states) or any(
            abs(sum(moments[k])/total-mu)>1e-12 for k,mu in partial.items()):
        raise ValueError("continuous phase law must reproduce first round-trip moment")
    return states


def _sample_phases(plate,i):
    if len(plate)==5:
        return [*plate[:2],*plate[4][i]]
    return plate


def _phase_grid(law,partial,profiles,selected,budget):
    """Share the same uniform drivers but allow sample-dependent sensitivities."""
    from math import isfinite
    if not profiles or not profiles.keys()<=partial.keys():
        raise ValueError("give phase profiles on partial devices")
    states = _quadrature(law,partial,budget)
    for name,profile in profiles.items():
        if (set(profile)!={"source","samples"} or not isinstance(profile["source"],str)
                or not profile["source"].strip() or len(profile["samples"])!=len(selected[name]["samples"])):
            raise ValueError("source a phase scale for each sampled ray")
        for state in states:
            state.setdefault("sample_phases",{})[name] = []
        for row in profile["samples"]:
            if (set(row)!={"scale","coherence"} or type(row["scale"]) not in (float,int)
                    or not isfinite(row["scale"]) or pt._power(row["coherence"])>1):
                raise ValueError("give finite signed phase scales and first moments")
            scale = row["scale"]
            def scaled(field):
                return {name:field[name]*scale}
            transformed = [dict(c,one_way_rad=scaled(c["one_way_rad"]),
                                axes_rad=[scaled(a) for a in c["axes_rad"]]) for c in law]
            samples = _quadrature(transformed,{name:row["coherence"]},budget)
            for state,ray in zip(states,samples,strict=True):
                state["sample_phases"][name].append([ray["one_way_rad"][name],ray["chord_radius"][name]])
    return states


def bind(*,study,system_id,films,max_samples=4096,enclose=False,conditioning=None,phase_states=None,
         phase_law=None,phase_profiles=None):
    """Bind calibration evidence and simulated two-port films to fresh process cells."""
    from . import process_lots, session
    from copy import deepcopy
    study,films,phase_states = deepcopy((study,films,phase_states))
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
    if phase_profiles is not None and phase_law is None:
        raise ValueError("phase profiles require a continuous phase law")
    if phase_states is not None or phase_law is not None:
        from math import isfinite
        partial = {d["id"]:d["stack"]["coherence"] for d in system["stacks"]
                   if d["id"] in selected and d["stack"].get("coherence",1)!=1}
        if not enclose or not partial:
            raise ValueError("give continuous films and partial plates")
        if phase_law is not None:
            if phase_states is not None:
                raise ValueError("choose either discrete states or a continuous law")
            phase_law = deepcopy(phase_law)
            budget = max_samples//sum(len(f["samples"])*(9 if f.get("heat_basis") else 1) for f in films)
            if phase_profiles is None:
                phase_states = _quadrature(phase_law,partial,budget)
            else:
                phase_profiles = deepcopy(phase_profiles)
                phase_states = _phase_grid(phase_law,partial,phase_profiles,selected,budget)
    if phase_states is not None and phase_law is None:
        if not phase_states:
            raise ValueError("give nonempty partial phase states")
        for state in phase_states:
            if (set(state)!={"weight","one_way_rad"} or not pt._power(state["weight"])
                    or set(state["one_way_rad"])!=set(partial)
                    or any(type(v) not in (int,float) or not isfinite(v) for v in state["one_way_rad"].values())):
                raise ValueError("give a positive weight and phase for each partial plate")
        total = fsum(state["weight"] for state in phase_states)
        for name,mu in partial.items():
            moment = sum(s["weight"]/total*exp(2j*s["one_way_rad"][name]) for s in phase_states)
            if abs(moment-mu)>1e-12:
                raise ValueError("phase distribution must reproduce first round-trip moment")
    result = process_lots.solve(**study)
    view = process_lots.posterior(result,stage=conditioning) if conditioning is not None else result
    base = next(s["table"]["data"] for s in view["systems"] if s["id"]==system_id)
    count = sum(len(m["process_boxes"]) for m in base["models"])
    if not count:
        raise ValueError("no retained material")
    if count*len(phase_states or [None])*sum(len(f["samples"])*(9 if f.get("heat_basis") else 1) for f in films)>max_samples:
        raise ValueError("film sample budget exceeded")
    models = {m["id"]:m for m in study["models"]}
    evidence = {k:v for k,v in result.items() if k in (
        "raw_csv","meter_domains","protocol_sha256","models","transfer_standards")}
    data = dict(format="process-films-2" if enclose else "process-films-1",
                kind="simulated",system=system,base=base,
                study_sha256=pt._digest(study),evidence=evidence,materials=models,cells=[],
                shared_instruments=study.get("shared_instruments",[]))
    if phase_states:
        if phase_law:
            data["phase_law"] = phase_law
            if phase_profiles:
                data["phase_profiles"] = phase_profiles
        # The power table uses wrapped Cauchy moments, not this joint law.
        base = dict(base,domain=[],models=[dict(m,ranges=[[] for _ in m["process_boxes"]])
                                          for m in base["models"]])
        data.update(base=base,format="process-films-3",phase_states=phase_states)
    with session() as run:
        for m in base["models"]:
            for i,box in enumerate(m["process_boxes"]):
                point = [a+(b-a)/2 for a,b in box]
                states = []
                for state in phase_states or [None]:
                    phases = state["one_way_rad"] if state else None
                    outputs = []
                    for name,stack,widths,info in _stacks(system,models[m["id"]]["indices"],point,selected,box,phases):
                        if phase_law and name in partial:
                            info["matched"].append(state["chord_radius"][name])
                            if name in state.get("sample_phases",{}):
                                info["matched"].append(state["sample_phases"][name])
                        f = selected[name]
                        film = _solve(run,name,system["source"],stack,f["samples"],
                                      f.get("distance_nm",(0,0)),widths if enclose else None,
                                      f.get("heat_basis",False),info.get("matched"))
                        outputs.append(dict(film,**info))
                    states.append(outputs)
                cell = dict(model=m["id"],index=i,point=point)
                cell.update(dict(states=states) if phase_states else dict(films=states[0]))
                data["cells"].append(cell)
    return dict(data=data,sha256=pt._digest(data))


if __name__=="__main__":
    import json
    import sys
    request = json.load(sys.stdin)
    json.dump((bind if "study" in request else solve)(**request),sys.stdout,allow_nan=False)
