"""Standalone standard-library reader for process-box power responses."""
from cmath import exp
from hashlib import sha256
import json
from math import fsum, isfinite, prod, cos, sin, radians, sqrt, pi, isclose
from itertools import product
import sys


def _digest(data):
    return sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def pack(system, models, confirmed, status, source, kind):
    """Keep each joint optical box as one row across all conditions."""
    data = dict(format="process-power-1", id=system["id"], source=system["source"],
                training_source=source, training_kind=kind, confirmed=confirmed, transfer=status,
                domain=[], models=models)
    layers = [dict(device=d["id"],layer=i,limits_nm=span)
              for d in system["stacks"] for i,span in enumerate(d.get("layer_errors_nm",[]))]
    if layers:
        data["layers"] = layers
    for row in system["rows"]:
        samples = [{k:v for k,v in ray.items() if k!="power_W"} for ray in row["samples"]]
        data["domain"].append(dict(id=row["id"],device=row["device"],quantity=row["quantity"],
                                   layer_span=row.get("layer_span"),samples=samples))
    return dict(data=data,sha256=_digest(data))


def _power(x):
    if type(x) not in (float,int) or not isfinite(x) or x<0:
        raise ValueError("expected nonnegative finite watts")
    return x


def read(*, table, rows, calibration_budget=False):
    """Integrate new incoherent powers at exact stored conditions only."""
    if type(calibration_budget) is not bool:
        raise ValueError("use a boolean calibration_budget")
    result = _score(table,rows,[])
    if calibration_budget:
        from copy import deepcopy
        nominal = dict(table["data"])
        if "converters" in nominal:
            nominal["converters"] = deepcopy(nominal["converters"])
        for channel in nominal.get("converters",[]):
            for sample in channel["samples"]:
                sample["error_norm"] = 0
        fixed = dict(data=nominal,sha256=_digest(nominal))
        centered = deepcopy(rows)
        def midpoint(span):
            a,b = span
            return [a+(b-a)/2]*2
        for row in centered:
            for port in row.get("ports",{}).values():
                port["dark_A"] = midpoint(port["dark_A"])
                for sample in port["samples"]:
                    sample["responsivity_A_W"] = midpoint(sample["responsivity_A_W"])
        # Diagnostics only. Never replace the original acceptance decision.
        for name,t,r in (("nominal_jones",fixed,rows),("centered_ports",table,centered),
                         ("both_fixed",fixed,centered)):
            check = _score(t,r,[])
            for c,d in zip(result["channels"],check["channels"]):
                key = "predicted_A" if "predicted_A" in d else "predicted_W"
                c.setdefault("calibration_budget",{})[name] = {
                    key:d[key],"unmatched_indices":d["unmatched_indices"]}
    return result


def _calibration(item):
    cal = item.get("calibration")
    if "calibration" not in item:
        return None
    if (not isinstance(cal,dict) or set(cal)!={"id","source","valid_s"}
            or not all(isinstance(cal[k],str) and cal[k].strip() for k in ("id","source"))):
        raise ValueError("name calibration and cite source and validity interval")
    a,b = cal["valid_s"]
    if any(type(t) not in (float,int) or not isfinite(t) for t in (a,b)) or a>b:
        raise ValueError("expected ordered finite validity interval")
    return cal


def _check_time(cal,row):
    if cal is not None:
        t = row.get("time_s")
        a,b = cal["valid_s"]
        if type(t) not in (float,int) or not isfinite(t) or not a<=t<=b:
            raise ValueError(f'give time_s in validity interval of calibration {cal["id"]}')


def _interval(span):
    lo,hi = map(_power,span)
    if lo>hi:
        raise ValueError("reversed calibration limits")
    return lo,hi


def _ports(row):
    if "ports" not in row:
        return None
    if set(row["ports"])!={"+","-"} or "limits_A" not in row or "uncovered_A" in row:
        raise ValueError("give both current ports, assign missing light to a terminal")
    if "contrast_limits" in row:
        lo,hi = row["contrast_limits"]
        if any(type(v) not in (int,float) for v in (lo,hi)) or not -1<=lo<=hi<=1:
            raise ValueError("require contrast limits in [-1,1]")
    result = {}
    for key,port in row["ports"].items():
        if (set(port)-{"calibration"}!={"source","dark_A","linear_max_A","samples"}
                or not isinstance(port["source"],str) or not port["source"].strip()):
            raise ValueError("cite detector calibration and give dark current, linear range and samples")
        _check_time(_calibration(port),row)
        samples = {}
        for sample in port["samples"]:
            wave = _power(sample["wavelength_nm"])
            if not wave or wave in samples or set(sample)!={"wavelength_nm","responsivity_A_W"}:
                raise ValueError("use unique positive detector wavelengths")
            samples[wave] = _interval(sample["responsivity_A_W"])
        result[key] = dict(dark=_interval(port["dark_A"]),samples=samples,
                           limit=_power(port["linear_max_A"]),source=port["source"])
    return result


def _hull(old,lo,hi):
    return [min(old[0],lo),max(old[1],hi)] if old else [lo,hi]


def _balance(row,ports,terms,ranges,channel):
    currents = {}
    inside = possible = True
    for key,port in ports.items():
        contributions = [port["dark"]]
        for route,(terminal,a,b) in terms:
            if terminal==key:
                x,y = _bounds(route,ranges)
                contributions.append((a*x,b*y))
        lo,hi = (fsum(v) for v in zip(*contributions))
        currents[key] = lo,hi
        info = channel["ports"][key]
        info["predicted_A"] = _hull(info["predicted_A"],lo,hi)
        inside &= hi<=port["limit"]
        possible &= lo<=port["limit"]
    (a,b),(c,d) = currents["+"],currents["-"]
    if "contrast_limits" in row:
        if a+c==0:
            channel["contrast_undefined_possible"] = True
            channel["contrast"] = [-1,1]
            inside = False
        else:
            low,high = (a-d)/(a+d),(b-c)/(b+c)
            channel["contrast"] = _hull(channel["contrast"],low,high)
            left,right = row["contrast_limits"]
            inside &= left<=low and high<=right
            possible &= low<=right and high>=left
    return a-d,b-c,inside,possible


def _compose(a,b):
    return tuple(tuple(x*u+y*v for u,v in zip(*b)) for x,y in a)


def _turn(angle):
    if angle in (0,90):
        c,s = int(angle==0),int(angle==90)
    else:
        c,s = cos(radians(angle)),sin(radians(angle))
    return ((c,s),(-s,c))


def _singular(matrix):
    (a,b),(c,d) = matrix
    x,y = abs(a)**2+abs(c)**2,abs(b)**2+abs(d)**2
    delta = sqrt((x-y)**2+4*abs(a.conjugate()*b+c.conjugate()*d)**2)
    upper = (x+y+delta)/2
    return abs(a*d-b*c)**2/upper if upper else 0,upper


def _scalar(pair):
    real,imag = pair
    if any(type(v) not in (float,int) or not isfinite(v) or abs(v)>1 for v in pair):
        raise ValueError("expected passive complex pairs")
    return complex(real,imag)


def _passive(rows,error):
    """Pivoted Schur test for S* S <= (1-error)^2 I in power coordinates."""
    if error>1:
        return False
    columns = list(zip(*rows))
    gram = [[(1-error)**2*(i==j)-sum(x.conjugate()*y for x,y in zip(a,b))
             for j,b in enumerate(columns)] for i,a in enumerate(columns)]
    active = list(range(len(columns)))
    while active:
        p = max(active,key=lambda i: gram[i][i].real)
        d = gram[p][p].real
        if d<=1e-14:
            return all(abs(gram[i][j])<=1e-14 for i in active for j in active)
        active.remove(p)
        for i in active:
            for j in active:
                gram[i][j] -= gram[i][p]*gram[p][j]/d
    return True


def _ports_passive(sides):
    if len(sides)>2:
        raise ValueError("a paired converter has at most two incident sides")
    first = next(iter(sides.values()))
    domain = next(iter(first.values()))[0].keys()
    planes = set()
    for pair in sides.values():
        if set(pair)!={"R","T"} or any(values.keys()!=domain for values,_ in pair.values()):
            raise ValueError("pair both ports on the same sample domain")
        planes.update(plane for _,plane in pair.values())
    if len(sides)==2 and len(planes)!=1:
        raise ValueError("use one common phase convention for simultaneous inputs")
    for key in domain:
        left = []
        errors = []
        for side,pair in enumerate(sides.values()):
            (r,er),(t,et) = (pair[q][0][key] for q in ("R","T"))
            errors.extend((er,et))
            if side==0:
                left = r+t
            else:
                # S = [[R_left,T_right],[T_left,R_right]].
                left = [a+b for a,b in zip(left,t+r)]
        if not _passive(left,sqrt(fsum(e*e for e in errors))):
            raise ValueError("cannot guarantee joint passivity within Jones error bounds")


def _register(sides, references):
    """Align both incident domains by conserved k_parallel / k0, retaining local keys."""
    if not any(references.values()):
        _ports_passive(sides)
        return
    if len(sides)!=2 or any(set(pair)!={"R","T"} for pair in sides.values()):
        raise ValueError("reference planes require both R,T pairs")
    aligned = {}
    phases = {}
    local = {}
    for side,pair in sides.items():
        r,t = (pair[q][0] for q in "RT")
        refs = references[side,"R"]
        if refs!=references[side,"T"] or r.keys()!=t.keys() or refs.keys()!=r.keys():
            raise ValueError("give consistent references for R and T at every angle")
        keys = local[side] = {}
        for key,ref in refs.items():
            wave,angle = key
            if set(ref)!={"n","tangent_n","distance_nm"}:
                raise ValueError("give exterior n, tangent_n and distance_nm")
            n,h,d = (_power(ref[k]) for k in ("n","tangent_n","distance_nm"))
            if not h<n or not isclose(h,n*sin(radians(angle)),rel_tol=1e-12,abs_tol=1e-14):
                raise ValueError("require a propagating mode with matching tangential index")
            mode = wave,h
            if mode in keys:
                raise ValueError("duplicate tangential mode")
            keys[mode] = key
            phases[side,mode] = exp(2j*pi*d*sqrt((n-h)*(n+h))/wave)
        aligned[side] = {q:({mode:lookup[key] for mode,key in keys.items()},planes)
                         for q,(lookup,planes) in pair.items()}
    _ports_passive(aligned)
    # Shift incident and outgoing planes outward. Unitary diagonal factors
    # preserve the block error norms and passivity checked at the faces.
    for side,pair in sides.items():
        other = next(name for name in sides if name!=side)
        for q,(lookup,_) in pair.items():
            for mode,key in local[side].items():
                phase = phases[side,mode]*phases[side if q=="R" else other,mode]
                matrix,error = lookup[key]
                lookup[key] = tuple(tuple(z*phase for z in row) for row in matrix),error
    return local


def _converters(data,process=None):
    known = {row["id"] for row in data["domain"]}
    result = {}
    groups = {}
    calibrations = {}
    devices = {}
    references = {}
    reflected = {}
    for channel in data["converters"]:
        name = channel["id"]
        if (set(channel)-{"device","calibration"}!={"id","kind","source","quantity","side","planes","samples"}
                or any(not isinstance(channel[k],str) or not channel[k].strip()
                       for k in ("id","source","side","planes"))
                or channel["quantity"] not in ("R","T") or name in known or name in result
                or channel["kind"] not in ("synthetic","simulated","measured","fitted")
                or not channel["samples"]):
            raise ValueError("name distinct sourced Jones channels with side and phase planes")
        cal = calibrations[name] = _calibration(channel)
        lookup = result[name] = {}
        refs = {}
        for item in channel["samples"]:
            key = _power(item["wavelength_nm"]),_power(item["angle_deg"])
            if (set(item)-{"error_norm","reference"}!={"wavelength_nm","angle_deg","matrix"} or key in lookup
                    or not key[0] or key[1]>=90):
                raise ValueError("give unique positive wavelengths and incidence in [0,90)")
            matrix = tuple(tuple(map(_scalar,r)) for r in item["matrix"])
            if cal and "error_norm" not in item:
                raise ValueError("specify calibration error at every sample")
            error = _power(item.get("error_norm",0))
            if len(matrix)!=2 or any(len(r)!=2 for r in matrix) or sqrt(_singular(matrix)[1])+error>1+1e-14:
                raise ValueError("expected a passive 2 by 2 Jones matrix")
            if "reference" in item:
                if "device" not in channel or not isinstance(item["reference"],dict):
                    raise ValueError("references require a paired device")
                refs[key] = item["reference"]
            lookup[key] = matrix,error
        if "device" in channel:
            device = channel["device"]
            if not isinstance(device,str) or not device.strip():
                raise ValueError("name the paired converter device")
            if devices.setdefault(device,cal)!=cal:
                raise ValueError("use one common calibration per paired device")
            pair = groups.setdefault(device,{}).setdefault(channel["side"],{})
            if channel["quantity"] in pair:
                raise ValueError("duplicate port for a paired converter")
            references.setdefault(device,{})[channel["side"],channel["quantity"]] = refs
            pair[channel["quantity"]] = lookup,channel["planes"]
            if channel["quantity"]=="R":
                reflected[device,channel["side"]] = name
    domains = {device:_register(sides,references[device]) for device,sides in groups.items()}
    if not result:
        raise ValueError("supply converter channels")
    if process is not None:
        # Actual passive stacks are a correlated subset of the product of
        # disks. Check their centers as usual before bounding deviations.
        for name,lookup in result.items():
            if len(process[name])!=len(lookup):
                raise ValueError("missing film radius")
            for key,radius in zip(lookup,process[name]):
                matrix,error = lookup[key]
                lookup[key] = matrix,error+_power(radius)
    partners = {}
    transmission = {}
    for a in data["converters"]:
        if "device" not in a:
            continue
        device,side = a["device"],a["side"]
        if a["quantity"]=="T":
            transmission[reflected[device,side]] = a["id"]
        if len(groups[device])==2:
            other = next(s for s in groups[device] if s!=side)
            values = groups[device][other]["R" if a["quantity"]=="T" else "T"][0]
            keys = domains[device]
            partners[a["id"]] = values if keys is None else {
                key:values[keys[other][mode]] for mode,key in keys[side].items()}
    return result,partners,calibrations,transmission


def attach(*, table, converters=(), observations=()):
    """Bind observed diagonal powers and fixed Jones channels to every process box."""
    data = table["data"]
    if data["format"]!="process-power-1" or _digest(data)!=table["sha256"]:
        raise ValueError("supply an intact process power table")
    if not (converters or observations):
        raise ValueError("supply converters or power observations")
    if observations:
        domain = list(data["domain"])
        extra = []
        for channel in observations:
            if (set(channel)!={"id","device","source","kind","side","quantity","samples"}
                    or any(not isinstance(channel[k],str) or not channel[k].strip()
                           for k in ("id","source","device","side"))
                    or channel["kind"] not in ("synthetic","simulated","measured","fitted")
                    or channel["quantity"] not in ("R","T")
                    or any(row["id"]==channel["id"] for row in domain)
                    or not channel["samples"]):
                raise ValueError("name distinct sourced power channels with incident side")
            rays = []
            for sample in channel["samples"]:
                ray = dict(sample)
                span = list(_interval(ray.pop("fraction")))
                if (span[1]>1 or set(ray)!={"wavelength_nm","angle_deg","polarization"}
                        or ray in rays or ray["polarization"] not in ("s","p")
                        or not _power(ray["wavelength_nm"]) or _power(ray["angle_deg"])>=90):
                    raise ValueError("use unique passive s or p observations at exact incidence")
                rays.append(ray)
                extra.append(span)
            domain.append(dict(channel,samples=rays,layer_span=None))
        models = [dict(model,ranges=[box+extra for box in model["ranges"]])
                  for model in data["models"]]
        data = dict(data,domain=domain,models=models)
    if converters:
        data = dict(data,format="process-jones-1",converters=converters)
        _converters(data)
    return dict(data=data,sha256=_digest(data))


def _modes(path):
    """Two fully coherent states realize any complex first-order coherence."""
    if "coherence" not in path:
        yield 1,path
        return
    launch = dict(path)
    mu = _scalar(launch.pop("coherence"))
    if abs(mu)>1 or "counter_jones" not in path:
        raise ValueError("use two inputs with complex coherence of modulus at most one")
    phase = mu/abs(mu) if mu else 1
    for sign in (1,-1):
        weight = (1+sign*abs(mu))/2
        if weight:
            fields = [sign*phase*_scalar(pair) for pair in path["counter_jones"]]
            yield weight,dict(launch,counter_jones=[[z.real,z.imag] for z in fields])


def _paths(row,domain,ports,converters,partners,calibrations,transmission):
    current = "limits_A" in row
    fields = {"limits_A","uncovered_A"} if current else {"limits_W","uncovered_W"}
    if ports:
        fields.update(("ports","contrast_limits"))
    if "time_s" in row and (type(row["time_s"]) not in (float,int) or not isfinite(row["time_s"])):
        raise ValueError("give finite acquisition time")
    if set(row)-{"id","paths","time_s"}-fields or not row["paths"]:
        raise ValueError("supply named paths and matching receiver limits")
    def compile_path(path):
        return _coherent(path,row,domain,ports,converters,partners,calibrations,transmission)
    for path in row["paths"]:
        modes = []
        for probability,launch in _modes(path):
            request = dict(launch)
            absorb = request.pop("absorb",False)
            if type(absorb) is not bool:
                raise ValueError("use a boolean absorb")
            route,weight = compile_path(request)
            if absorb:
                if "cavity" in request:
                    raise ValueError("use cavity trace for layer loads")
                prefix,last = request["steps"][:-1],request["steps"][-1]
                if last["channel"] not in transmission:
                    raise ValueError("terminate absorption at a paired R channel")
                t = dict(last,channel=transmission[last["channel"]])
                passed,_ = compile_path(dict(request,steps=prefix+[t]))
                incoming = compile_path(dict(request,steps=prefix))[0] if prefix else []
                route = (None if None in (incoming,route,passed) else
                         dict(incoming=incoming,reflected=route,passed=passed))
            modes.append((probability,route))
        # Keep the user's path index and count the incident watts only once.
        yield (None if any(r is None for _,r in modes) else
               modes[0][1] if len(modes)==1 else dict(modes=modes)),weight


class _UnresolvedReturn(ArithmeticError):
    """A feedback inverse could be singular in this process cell."""


def _product(a,b):
    x,r = a
    y,s = b
    return _compose(x,y),sqrt(_singular(x)[1])*s+r*(sqrt(_singular(y)[1])+s)


def _add(a,b):
    x,r = a
    y,s = b
    return tuple(tuple(c+d for c,d in zip(u,v)) for u,v in zip(x,y)),r+s


def _feedback(loop):
    ((a,b),(c,d)),r = loop
    gap = ((1-a,-b),(-c,1-d))
    lower = sqrt(_singular(gap)[0])
    if not lower>r:
        raise _UnresolvedReturn("return inverse not enclosed")
    det = (1-a)*(1-d)-b*c
    return (((1-d)/det,b/det),(c/det,(1-a)/det)),r/lower/(lower-r)


def _port_table(config,wave):
    """Match optical power-wave ports in the caller's local s,p order."""
    table = config["table"]
    channels = config["channels"]
    planes = config["reference_planes_nm"]
    labels = table["channels"]
    if (table["power_unit"]!="W" or table["phase"]!="exp(-iwt)"
            or table["basis"]!="orthogonal_power_waves"
            or table["kind"] not in ("measured","synthetic","simulated","calculated","fitted")
            or any(not isinstance(s,str) or not s.strip() for s in (config["source"],table["source"],*labels))
            or len(channels)!=len(labels) or len(set(labels))!=len(labels)
            or set(channels)!=set(labels) or len(planes)!=len(labels)
            or len(table["reference_planes_nm"])!=len(labels)):
        raise ValueError("register distinct sourced orthogonal unit-watt channels and planes")
    order = [labels.index(k) for k in channels]
    if any(type(d) not in (float,int) or not isfinite(d) or d!=table["reference_planes_nm"][i]
           for i,d in zip(order,planes)):
        raise ValueError("align reference planes before connecting the network")
    matches = [s for s in table["samples"] if s["wavelength_nm"]==wave]
    if not matches:
        return None
    if len(matches)!=1:
        raise ValueError("ambiguous interconnect wavelength")
    sample, = matches
    if sample.get("status","solved") not in ("solved","matched") or sample["S"] is None:
        return None
    matrix = sample["S"]
    if len(matrix)!=len(labels) or any(len(row)!=len(labels) for row in matrix):
        raise ValueError("supply complete interconnect matrices")
    error = _power(config["error_norm"])
    for record in (sample,sample.get("deembedding",{}),sample.get("alignment",{})):
        error += _power(record.get("S_error_frobenius_bound",0))
        for field in ("absolute_error_bounds","phase_only_error"):
            bounds = record.get(field)
            if bounds is not None:
                if len(bounds)!=len(labels) or any(len(row)!=len(labels) for row in bounds):
                    raise ValueError("supply complete interconnect error matrices")
                error += sqrt(fsum(_power(v)**2 for row in bounds for v in row))
    return dict(output=config["output"],error_norm=error,
                matrix=[[matrix[i][j] for j in order] for i in order])


def _mesh(config,elements,matrix,visits):
    """Compose a passive Jones interconnect with two-sided scattering blocks."""
    count = 2*len(elements)
    rows = config["matrix"]
    output = config["output"]
    if (len(rows)%2 or type(output) is not int or not 0<=output<len(rows)//2-count
            or any(len(row)!=len(rows) for row in rows)):
        raise ValueError("give square s,p interconnect with an external output")
    rows = [[_scalar(pair) for pair in row] for row in rows]
    error = config.get("error_norm",0)
    if not _passive(rows,error):
        raise ValueError("require passive interconnect in joint power coordinates")

    def block(i,j):
        return tuple(tuple(row[2*j:2*j+2]) for row in rows[2*i:2*i+2]),error

    zero = (((0,0),(0,0)),0)
    # x_i = rhs_i + sum_j A_ij x_j, with the chosen output as a final sink.
    system = []
    rhs = []
    for i in [*range(count),count+output]:
        rhs.append(_product(block(i,count),(matrix,0)))
        terms = {}
        for k,(_,_,r,t,back_t,back_r) in enumerate(elements):
            for j,pair in enumerate(((r,back_t),(t,back_r))):
                link = block(i,2*k+j)
                if link==zero:
                    continue
                for side,scatter in enumerate(pair):
                    index = 2*k+side
                    terms[index] = _add(terms.get(index,zero),_product(link,scatter))
        system.append(terms)

    # At pivot i, eliminate all repeated self returns. Preserve the row
    # for back substitution so bilateral heating sees both incident fields.
    for i in range(count):
        row = system[i]
        inverse = _feedback(row.pop(i,zero))
        rhs[i] = _product(inverse,rhs[i])
        system[i] = {k:_product(inverse,v) for k,v in row.items()}
        for j in range(i+1,count+1):
            if i not in system[j]:
                continue
            link = system[j].pop(i)
            rhs[j] = _add(rhs[j],_product(link,rhs[i]))
            for k,value in system[i].items():
                system[j][k] = _add(system[j].get(k,zero),_product(link,value))
    if visits is not None:
        for i in reversed(range(count)):
            for k,value in system[i].items():
                rhs[i] = _add(rhs[i],_product(value,rhs[k]))
        for k,(name,key,*_) in enumerate(elements):
            (x,ex),(y,ey) = rhs[2*k:2*k+2]
            visits.append((name,key,tuple(v for v,_ in x),tuple(v for v,_ in y),
                           sqrt(ex**2+ey**2)))
    field,radius = rhs[-1]
    return [(field,None,radius)]


def _cavity(path,row,converters,partners,calibrations,transmission,matrix,visits):
    """Eliminate all coherent returns from the last device to the first."""
    config = path["cavity"]
    steps = path["steps"]
    imported = set(config)=={"table","channels","reference_planes_nm","source","error_norm","output"}
    mesh = imported or set(config)=={"matrix","output"}
    if "counter_jones" in path or "jones" not in path:
        raise ValueError("give one external Jones input")
    if not mesh and (set(config)!={"output","links"} or config["output"] not in ("R","T")
                     or not config["links"] or len(config["links"])+1!=len(steps)):
        raise ValueError("give R or T output and one link per gap")
    links = []
    for link in config.get("links",[]):
        if set(link)!={"amplitude","forward_deg","reverse_deg"}:
            raise ValueError("give one-way complex amplitude and two basis rotations")
        z = _scalar(link["amplitude"])
        angles = (link["forward_deg"],link["reverse_deg"])
        if abs(z)>1 or any(type(v) not in (float,int) or not isfinite(v) for v in angles):
            raise ValueError("use passive links and finite basis angles")
        links.append([(_compose(((z,0),(0,z)),_turn(v)),0) for v in angles])
    elements = []
    wave = steps[0]["ray"]["wavelength_nm"]
    for step in steps:
        name,ray = step["channel"],step["ray"]
        if (set(step)!={"channel","ray"} or name not in partners or name not in transmission
                or set(ray)!={"wavelength_nm","angle_deg","polarization"}
                or ray["polarization"]!="jones" or _power(ray["wavelength_nm"])!=wave or not wave):
            raise ValueError("give paired reflection channels at one wavelength")
        _check_time(calibrations[name],row)
        key = wave,_power(ray["angle_deg"])
        t = transmission[name]
        if key not in converters[name]:
            return None
        elements.append((name,key,converters[name][key],converters[t][key],
                         partners[name][key],partners[t][key]))
    zero = (((0,0),(0,0)),0)
    if imported:
        config = _port_table(config,wave)
        if config is None:
            return None
    if mesh:
        return _mesh(config,elements,matrix,visits)
    downstream = zero
    factors = []
    for i in reversed(range(len(elements))):
        name,key,r,t,back_t,back_r = elements[i]
        load = zero
        if i<len(links):
            forward,reverse = links[i]
            load = _product(reverse,_product(downstream,forward))
        through = _product(_feedback(_product(back_r,load)),t)
        counter = _product(load,through)
        downstream = _add(r,_product(back_t,counter))
        factors.append((through,counter))
    field = matrix,0
    reflected = _product(downstream,field)
    for i,((name,key,*_),(through,counter)) in enumerate(zip(elements,reversed(factors))):
        if visits is not None:
            reverse,error = _product(counter,field)
            visits.append((name,key,tuple(a for a,_ in field[0]),tuple(a for a,_ in reverse),
                           sqrt(field[1]**2+error**2)))
        field = _product(through,field)
        if i<len(links):
            field = _product(links[i][0],field)
    output,radius = reflected if config["output"]=="R" else field
    return [(output,None,radius)]


def _coherent(path,row,domain,ports,converters,partners,calibrations,transmission,visits=None):
    """Compile one coherent path, retaining missing branches."""
    current = "limits_A" in row
    fields = {"power_W","steps"}
    if "cavity" in path:
        fields.add("cavity")
    if current:
        fields.add("port")
        if not ports:
            fields.add("responsivity_A_W")
    if "jones" in path:
        fields.add("jones")
        if "counter_jones" in path:
            fields.add("counter_jones")
    if set(path)!=fields or not path["steps"]:
        raise ValueError("give launch watts, steps and detector settings for currents")
    weight = _power(path["power_W"])
    if current:
        if path["port"] not in ("+","-"):
            raise ValueError("use + or - detector terminal")
        if not ports:
            weight = _power(weight*_power(path["responsivity_A_W"]))
            if path["port"]=="-":
                weight = -weight
    route = []
    error = 0
    matrix = _turn(0)
    labels = ("s","p")
    if "jones" in path:
        x,y = map(_scalar,path["jones"])
        u,v = map(_scalar,path.get("counter_jones",[[0,0],[0,0]]))
        if abs(abs(x)**2+abs(y)**2+abs(u)**2+abs(v)**2-1)>1e-14:
            raise ValueError("launch Jones vector must have unit norm")
        labels = ("jones",)
        matrix = ((x,0),(y,0))
    if "cavity" in path:
        wave = path["steps"][0]["ray"]["wavelength_nm"]
        try:
            route = _cavity(path,row,converters,partners,calibrations,transmission,matrix,visits)
        except _UnresolvedReturn:
            if visits is not None:
                raise
            route = None
    for j,step in enumerate(() if "cavity" in path else path["steps"]):
        if (set(step)-{"channel","ray","turn_deg"} or step["channel"] not in domain and step["channel"] not in converters):
            raise ValueError("use a known channel and a ray without power")
        ray = step["ray"]
        wave = ray["wavelength_nm"]
        turn = step.get("turn_deg",0)
        if (type(wave) not in (int,float) or not isfinite(wave) or wave<=0
                or ray.get("polarization") not in labels
                or type(ray.get("angle_deg")) not in (int,float) or not isfinite(ray["angle_deg"])
                or type(turn) not in (float,int) or not isfinite(turn)
                or "power_W" in ray or "weight" in ray):
            raise ValueError("require a matching s, p or jones launch label and finite basis turn")
        if j==0:
            launch = wave,ray["polarization"]
            if "counter_jones" in path and (turn!=0 or step["channel"] not in partners):
                raise ValueError("launch both vectors in local bases on a two-sided converter")
        if (wave,ray["polarization"])!=launch:
            raise ValueError("keep wavelength and launch label, use turn_deg to change basis")
        if j==0 and launch[1]=="p":
            matrix = _turn(90)
        matrix = _compose(_turn(turn % 180),matrix)
        if step["channel"] in converters:
            if set(ray)!={"wavelength_nm","angle_deg","polarization"}:
                raise ValueError("give exact converter wavelength, incidence and launch label")
            _check_time(calibrations[step["channel"]],row)
            value = converters[step["channel"]].get((wave,ray["angle_deg"]))
            if value is None:
                route = None
            else:
                if visits is not None:
                    rear = (u,v) if j==0 else (0,0)
                    visits.append((step["channel"],(wave,ray["angle_deg"]),
                                   tuple(a for a,_ in matrix),rear,error))
                nominal,radius = value
                # Telescoping products of contractions bound the net field error.
                error += radius
                matrix = _compose(nominal,matrix)
                if j==0 and "counter_jones" in path:
                    other,second = partners[step["channel"]][wave,ray["angle_deg"]]
                    error = radius*sqrt(abs(x)**2+abs(y)**2)+second*sqrt(abs(u)**2+abs(v)**2)
                    matrix = tuple((z+c*u+d*v,0) for (z,_),(c,d) in zip(matrix,other))
            continue
        offset,channel = domain[step["channel"]]
        if j+1<len(path["steps"]) and channel["quantity"] not in ("R","T"):
            raise ValueError("absorption must terminate a path")
        if route is None:
            continue
        active = {0} if not route else {i for i,index in enumerate(route[-1][1]) if index is not None}
        indices = [None,None]
        for i,label in enumerate("sp"):
            if not error and not any(matrix[i][k] for k in active):
                continue
            target = dict(ray,polarization=label)
            if target not in channel["samples"]:
                route = None
                break
            indices[i] = offset+channel["samples"].index(target)
        if route is not None:
            route.append((matrix,indices,error))
            error = 0
            matrix = _turn(0)
    if "cavity" not in path and route is not None and (not route or error or matrix!=_turn(0)):
        route.append((matrix,None,error))
    if ports:
        samples = ports[path["port"]]["samples"]
        if wave not in samples:
            raise ValueError("missing detector calibration at path wavelength")
        a,b = samples[wave]
        weight = path["port"],weight*a,weight*b
    return route,weight


def _bounds(route,ranges):
    """Unknown phase bounds from |Re(E1 E2*)| <= sqrt(P1 P2)."""
    if route is None:
        return 0,1
    if isinstance(route,dict):
        if "modes" in route:
            parts = [(w,_bounds(r,ranges)) for w,r in route["modes"]]
            return tuple(fsum(w*span[i] for w,span in parts) for i in (0,1))
        a,b = _bounds(route["incoming"],ranges)
        r,s = _bounds(route["reflected"],ranges)
        t,u = _bounds(route["passed"],ranges)
        return max(0,a-s-u),max(0,b-r-t)
    a,b = (1,1),(0,0)
    total = (1,1)
    for matrix,indices,error in route:
        if error or matrix!=_turn(0):
            low,high = _singular(matrix)
            delta = error*sqrt(total[1])
            if error:
                low,high = max(0,sqrt(low)-error)**2,min(1,sqrt(high)+error)**2
            def component(row):
                c,s = map(abs,row)
                lo = max(0,c*sqrt(a[0])-s*sqrt(b[1]),s*sqrt(b[0])-c*sqrt(a[1]))
                hi = c*sqrt(a[1])+s*sqrt(b[1])
                return max(0,lo-delta)**2,min(total[1]*high,(hi+delta)**2)
            a,b = tuple(map(component,matrix))
            total = max(total[0]*low,a[0]+b[0]),min(total[1]*high,a[1]+b[1])
        if indices is None:
            break
        f,g = [(0,0) if i is None else ranges[i] for i in indices]
        a = a[0]*f[0],a[1]*f[1]
        b = b[0]*g[0],b[1]*g[1]
        total = (max(a[0]+b[0],total[0]*min(f[0],g[0])),
                 min(a[1]+b[1],total[1]*max(f[1],g[1])))
    return total


def _phase_paths(row,domain,ports,states):
    compiled = [_paths(row,domain,ports,*channels) for _,channels in states]
    for paths in zip(*compiled,strict=True):
        modes = [(w,path[0]) for (w,_),path in zip(states,paths)]
        yield (None if any(r is None for _,r in modes) else dict(modes=modes)),paths[0][1]


def _score(table, rows, grades, process=None, states=None):
    data = table["data"]
    if data["format"] not in ("process-power-1","process-jones-1") or _digest(data)!=table["sha256"]:
        raise ValueError("unrecognized or changed process table")
    channels_in = _converters(data,process) if data["format"]=="process-jones-1" else ({},{},{},{})
    domain = {}
    start = 0
    for channel in data["domain"]:
        domain[channel["id"]] = start,channel
        start += len(channel["samples"])
    if not rows or len({r["id"] for r in rows})!=len(rows):
        raise ValueError("give distinct channel ids")
    channels, weights = [], []
    for row in rows:
        if "paths" not in row and set(row)-{"id","device","quantity","layer_span","limits_W","samples","uncovered_W"}:
            raise ValueError("unexpected channel fields")
        if "paths" not in row:
            offset,channel = domain[row["id"]]
            if any(channel[k]!=row.get(k) for k in ("device","quantity","layer_span")):
                raise ValueError("incompatible channel")
        current = "limits_A" in row
        unit = "A" if current else "W"
        low,high = row["limits_"+unit]
        if (any(type(x) not in (int,float) or not isfinite(x) for x in (low,high))
                or low>high or (not current and low<0)):
            raise ValueError("invalid receiver limits")
        extra = _power(row.get("uncovered_"+unit,0))
        ports = _ports(row)
        terms,unknown = [],[]
        if "paths" in row:
            routes = _phase_paths(row,domain,ports,states) if states else _paths(row,domain,ports,*channels_in)
            for i,(route,weight) in enumerate(routes):
                if route is None:
                    unknown.append(i)
                terms.append((route,weight))
        for i,sample in enumerate(row.get("samples",[])):
            ray = dict(sample)
            watts = _power(ray.pop("power_W"))
            if any(type(ray.get(k)) not in (int,float) or not isfinite(ray[k])
                   for k in ("wavelength_nm","angle_deg")) or ray["wavelength_nm"]<=0:
                raise ValueError("give finite angle and positive wavelength")
            if ray in channel["samples"]:
                terms.append(([(_turn(0),(offset+channel["samples"].index(ray),None),0)],watts))
            else:
                terms.append((None,watts))
                unknown.append(i)
        total = fsum(w[2] if ports else abs(w) for path,w in terms if path is not None)
        absent = extra+fsum(w[2] if ports else abs(w) for path,w in terms if path is None)
        _power(total+absent)
        channels.append({"id":row["id"],"covered_"+unit:total,"uncovered_"+unit:absent,
                         "unmatched_indices":unknown,"limits_"+unit:[low,high],"predicted_"+unit:None})
        if "time_s" in row:
            channels[-1]["time_s"] = row["time_s"]
        if ports:
            channels[-1]["ports"] = {k:dict(source=v["source"],linear_max_A=v["limit"],predicted_A=None)
                                      for k,v in ports.items()}
            if "contrast_limits" in row:
                channels[-1].update(contrast=None,contrast_undefined_possible=False,
                                    contrast_limits=row["contrast_limits"])
        weights.append((unit,extra,terms,ports))

    for model in data["models"]:
        for ranges in model["ranges"]:
            if len(ranges)!=start:
                raise ValueError("incomplete box")
            inside = possible = True
            for row,c,(unit,extra,terms,ports) in zip(rows,channels,weights):
                if ports:
                    lo,hi,linear,maybe = _balance(row,ports,terms,ranges,c)
                    inside &= linear
                    possible &= maybe
                else:
                    spans = []
                    for path,w in terms:
                        x,y = _bounds(path,ranges)
                        spans.append((w*x,w*y) if w>=0 else (w*y,w*x))
                    lo = fsum(x for x,_ in spans)-(extra if unit=="A" else 0)
                    hi = fsum(y for _,y in spans)+extra
                c["predicted_"+unit] = _hull(c["predicted_"+unit],lo,hi)
                left,right = c["limits_"+unit]
                inside &= left<=lo and hi<=right
                possible &= lo<=right and hi>=left
            grades.append("pass" if inside else "unresolved" if possible else "fail")
    decision = grades[0] if data["confirmed"] and grades and len(set(grades))==1 else "unresolved"
    return dict(id=data["id"],channels=channels,decision=decision,transfer=data["transfer"],
                acceptance=decision if data["transfer"]=="feasible" else "unresolved",
                **({"conditioning":data["conditioning"]} if "conditioning" in data else {}))



def plan(*, table, rows, options):
    """Search priced layer controls without fitting or solving optical fields."""
    grades = []
    baseline = _score(table,rows,grades)
    data = table["data"]
    layers = {(r["device"],r["layer"]):(i,r["limits_nm"]) for i,r in enumerate(data.get("layers",[]))}
    if not layers or not options:
        raise ValueError("export independent layer errors and supply control options")
    boxes = [b for m in data["models"] for b in m["layer_boxes_nm"]]
    if len(boxes)!=len(grades):
        raise ValueError("missing layer boxes")
    groups, ids = {}, set()
    for option in options:
        key = option["device"],option["layer"]
        name, cost = option["id"], option["cost"]
        if (set(option)!={"id","device","layer","cost","limits_nm"} or
                not isinstance(name,str) or not name.strip() or name in ids or
                type(cost) is not int or cost<=0 or type(key[1]) is not int or key not in layers):
            raise ValueError("name unique actions with positive integer costs on independent layers")
        ids.add(name)
        i,(lo,hi) = layers[key]
        a,b = option["limits_nm"]
        if (any(type(x) not in (int,float) or not isfinite(x) for x in (a,b))
                or not lo<=a<=b<=hi):
            raise ValueError("control must be inside original thickness error interval")
        # Closed faces are included in the adjacent retained box. Keep all
        # incident cells for a point constraint, which has no interior.
        def intersects(box):
            l,h = box[i]
            return l<=a<=h if a==b else l<b and h>a
        mask = sum(1<<j for j,box in enumerate(boxes) if intersects(box))
        groups.setdefault(key,[(None,0,-1)]).append((name,cost,mask))
    if prod(map(len,groups.values()))>65536:
        raise ValueError("reduce the number of control combinations")
    passing = sum(1<<i for i,g in enumerate(grades) if g=="pass")
    failing = sum(1<<i for i,g in enumerate(grades) if g=="fail")
    counts = dict.fromkeys(("pass","fail","unresolved"),0)
    best = uncertain = None
    best_mask = 0
    for items in product(*groups.values()):
        mask = (1<<len(boxes))-1
        for _,_,bits in items:
            mask &= bits
        decision = "unresolved"
        if data["confirmed"] and mask:
            if not mask & ~passing:
                decision = "pass"
            elif not mask & ~failing:
                decision = "fail"
        counts[decision] += 1
        cost = sum(item[1] for item in items)
        candidate = dict(cost=cost,selected=[name for name,_,_ in items if name is not None],
                         boxes=mask.bit_count() if hasattr(int,"bit_count") else bin(mask).count("1"))
        if decision=="pass" and (best is None or cost<best["cost"]):
            best = candidate
            best_mask = mask
        if decision=="unresolved" and (uncertain is None or cost<uncertain["cost"]):
            uncertain = candidate
    prediction = None
    if best is not None:
        narrowed = []
        bits = iter(range(len(boxes)))
        for m in data["models"]:
            ranges = [r for r in m["ranges"] if (1<<next(bits)) & best_mask]
            narrowed.append(dict(m,ranges=ranges))
        subset = dict(data,models=narrowed)
        prediction = read(table=dict(data=subset,sha256=_digest(subset)),rows=rows)
    label = "conditioned_pass" if "conditioning" in data else "blind_pass"
    return dict(baseline=baseline,counts=counts,**{label:best},lowest_unresolved=uncertain,
                prediction=prediction,
                accepted=best if data["transfer"]=="feasible" else None)


def _context(data):
    base = data["base"]
    fields = {"conditioning":base["conditioning"]} if "conditioning" in base else {}
    if "thermal" in data:
        fields.update(thermal_sha256=_digest(data["thermal"]),thermal_state=("illumination_hull" if "illumination_vertices" in data["thermal"] else "fixed_heating_paths"))
    return fields


def _states(data,cell):
    if data["format"]!="process-films-3":
        return [(1,cell["films"])]
    total = fsum(s["weight"] for s in data["phase_states"])
    return [(s["weight"]/total,f) for s,f in zip(data["phase_states"],cell["states"],strict=True)]


def _phase_receiver(part,states,rows):
    channels = []
    if any("paths" not in row for row in rows):
        raise ValueError("use path rows with a phase ensemble")
    for weight,films in states:
        converters = [c for f in films for c in f["converters"]]
        errors = {c["id"]:[e[j] for e in f["process_radii"]] for f in films
                  for j,c in enumerate(f["converters"])}
        channels.append((weight,_converters(dict(part,converters=converters),errors)))
    return _score(dict(data=part,sha256=_digest(part)),rows,[],states=channels)


def replay(*, bundle, rows, calibration_budget=False):
    """Read each film at its own process midpoint against only that cell's powers."""
    data = bundle["data"]
    enclosed = data["format"] in ("process-films-2","process-films-3")
    if not (enclosed or data["format"]=="process-films-1") or bundle["sha256"]!=_digest(data):
        raise ValueError("expected intact process film bundle")
    base = data["base"]
    entries = []
    exact = True
    cells = iter(data["cells"])
    for model in base["models"]:
        if len(model["ranges"])!=len(model["process_boxes"]):
            raise ValueError("incomplete process boxes")
        for i,box in enumerate(model["process_boxes"]):
            cell = next(cells,None)
            if not cell or cell["model"]!=model["id"] or cell["index"]!=i:
                raise ValueError("missing or mismatched film cell")
            fixed = all(a==b for a,b in box)
            exact &= fixed
            part = dict(base,models=[dict(ranges=[model["ranges"][i]])])
            if data["format"]=="process-films-3":
                if calibration_budget:
                    raise ValueError("use midpoint bundles for calibration diagnostics")
                result = _phase_receiver(part,_states(data,cell),rows)
                entries.append(dict(model=cell["model"],index=i,point=cell["point"],
                                    channels=result["channels"],decision=result["decision"]))
                continue
            converters = [c for film in cell["films"] for c in film["converters"]]
            table = attach(table=dict(data=part,sha256=_digest(part)),converters=converters)
            if enclosed:
                if calibration_budget:
                    raise ValueError("use midpoint bundles for calibration diagnostics")
                process = {}
                for film in cell["films"]:
                    errors = film["process_radii"]
                    if any(len(e)!=4 for e in errors) or len(film["converters"])!=4:
                        raise ValueError("give both R,T error pairs")
                    for j,c in enumerate(film["converters"]):
                        process[c["id"]] = [e[j] for e in errors]
                result = _score(table,rows,[],process)
            else:
                result = read(table=table,rows=rows,calibration_budget=calibration_budget)
            entries.append(dict(model=cell["model"],index=i,point=cell["point"],
                                channels=result["channels"],decision=result["decision"]))
    if not entries or next(cells,None) is not None:
        raise ValueError("wrong number of film cells")
    grades = {e["decision"] for e in entries}
    decision = entries[0]["decision"] if (exact or enclosed) and len(grades)==1 else "unresolved"
    if not enclosed:
        for e in entries:
            e["sample_decision"] = e.pop("decision")
    scope = "continuous" if enclosed else "points" if exact else "centers"
    return dict(id=base["id"],scope=scope,cells=entries,
                transfer=base["transfer"],decision=decision,
                acceptance=decision if base["transfer"]=="feasible" else "unresolved",
                **_context(data))


def mixture(*,bundle,rows):
    """Enclose detector watts or signed current over incoherent illumination mixtures."""
    if not rows or any(not vertex for vertex in rows):
        raise ValueError("give detector rows at each illumination vertex")
    contract = [{k:v for k,v in row.items() if k!="paths"} for row in rows[0]]
    if any([{k:v for k,v in row.items() if k!="paths"} for row in vertex]!=contract
           or any("paths" not in row for row in vertex) for vertex in rows):
        raise ValueError("keep detector definitions fixed across illumination vertices")
    settings = bundle["data"].get("thermal",{})
    if len(settings.get("illumination_vertices",rows))!=len(rows):
        raise ValueError("match the number of heating vertices")
    reports = [replay(bundle=bundle,rows=vertex) for vertex in rows]
    cells = []
    for group in zip(*(r["cells"] for r in reports)):
        channels = []
        for col in zip(*(g["channels"] for g in group)):
            unit = "A" if "limits_A" in col[0] else "W"
            key = "predicted_"+unit
            span = [min(c[key][0] for c in col),max(c[key][1] for c in col)]
            channels.append({"id":col[0]["id"],key:span})
        cells.append(dict(model=group[0]["model"],index=group[0]["index"],channels=channels))
    # Opposite violations at two vertices need not exclude their mixtures.
    passed = all(r["acceptance"]=="pass" for r in reports)
    return dict(vertices=reports,cells=cells,acceptance="pass" if passed else "unresolved",
                **_context(bundle["data"]))


def _heat_weights(launch):
    if not {"power_W","jones"}<=set(launch)<={"power_W","jones","counter_jones","coherence"}:
        raise ValueError("use front Jones launch with optional rear and coherence")
    power = _power(launch["power_W"])
    front = tuple(map(_scalar,launch["jones"]))
    rear = tuple(map(_scalar,launch.get("counter_jones",[[0,0],[0,0]])))
    if (len(front)!=2 or len(rear)!=2
            or abs(fsum(abs(z)**2 for z in front+rear)-1)>1e-14):
        raise ValueError("use normalized two-component Jones vectors")
    mu = _scalar(launch.get("coherence",[1,0]))
    if abs(mu)>1 or "coherence" in launch and "counter_jones" not in launch:
        raise ValueError("use two inputs for coherence with modulus at most one")
    return power,_probe_weights(front,rear,mu)


def _probe_weights(front,rear,mu):
    weights = []
    for x,y in zip(front,rear):
        # Q(x,y) has cross term 2 Re(conj(x) mu y H12).
        z = x.conjugate()*mu*y
        shift = z.real+z.imag
        weights.extend((abs(x)**2-shift,abs(y)**2-shift,2*z.real,2*z.imag))
    return weights


def reheat(*,bundle,illuminations):
    """Sum mutually incoherent launches on an exported layer absorption basis."""
    data = bundle["data"]
    if data["format"] not in ("process-films-2","process-films-3") or bundle["sha256"]!=_digest(data) or not illuminations:
        raise ValueError("give intact continuous bundle and illuminations")
    requests = []
    for item in illuminations:
        i = item["sample_index"]
        if set(item)!={"device","sample_index","launch"} or type(i) is not int or i<0:
            raise ValueError("give device, zero-based sample_index and launch")
        requests.append((item["device"],i,*_heat_weights(item["launch"])))
    cells = []
    for cell in data["cells"]:
        groups = {}
        for probability,state in _states(data,cell):
            films = {f["converters"][0]["device"]:f for f in state}
            for device,i,power,weights in requests:
                film = films.get(device,{})
                if i>=len(film.get("heat_basis",())):
                    raise ValueError("missing heat_basis for selected device or sample")
                _add_load(groups,device,film,i,probability*power,weights,0,1)
        cells.append(dict(model=cell["model"],index=cell["index"],loads=groups))
    base = data["base"]
    return dict(id=base["id"],transfer=base["transfer"],kind="simulated",cells=cells,
                **_context(data))


def _add_load(groups,device,film,i,power,weights,error,incident):
    probes = film["heat_basis"][i]
    count = len(film["stack"]["layers"])
    totals = groups.setdefault(device,dict(layer_W=[0]*count,layer_ranges_W=[[0,0] for _ in range(count)]))
    for j in range(count):
        terms = [(w,b["center"][j],b["ranges"][j]) for w,b in zip(weights,probes)]
        center = fsum(w*v for w,v,_ in terms)
        lo = fsum(w*(a if w>=0 else b) for w,_,(a,b) in terms)
        hi = fsum(w*(b if w>=0 else a) for w,_,(a,b) in terms)
        # For each physical realization the layer dissipation amplitude
        # is a contraction. Upstream field variation adds at most error.
        if error and any(probe["ranges"][j][1] for probe in probes):
            lo = max(0,sqrt(max(0,lo))-error)**2
            hi = (sqrt(max(0,hi))+error)**2
        totals["layer_W"][j] += power*max(0,min(1,center))
        totals["layer_ranges_W"][j][0] += power*max(0,min(1,lo))
        totals["layer_ranges_W"][j][1] += power*max(0,min(incident,hi))


def _launches(paths,transmission):
    """Share absorption up to and including the first R/T fork of each new leaf."""
    reflection = {v:k for k,v in transmission.items()}
    for source in paths:
        if "branches" not in source:
            yield source,0
            continue
        launch = dict(source)
        branches = launch.pop("branches")
        if "steps" in launch or "cavity" in launch or not isinstance(branches,list) or not branches:
            raise ValueError("supply a nonempty list of branch step lists instead of steps")
        root = {}
        for steps in branches:
            if not isinstance(steps,list) or not steps:
                raise ValueError("give a nonempty route for each output")
            node = root
            shared = 0
            for step in steps:
                name = step["channel"]
                incident = (reflection.get(name,name),step["ray"],step.get("turn_deg",0))
                if "leaf" in node:
                    raise ValueError("a terminal output cannot also feed a downstream device")
                if "incident" in node:
                    if node["incident"]!=incident:
                        raise ValueError("split one incident beam only into matching R and T")
                    shared += 1
                else:
                    node.update(incident=incident,children={})
                node = node["children"].setdefault(name,{})
            if node:
                raise ValueError("duplicate or truncated branch")
            node["leaf"] = True
            yield dict(launch,steps=steps),shared


def _trace_cell(cell,paths,data):
    if data["format"]!="process-films-3":
        return _trace_state(cell,paths)
    states = _states(data,cell)
    traces = [_trace_state(dict(cell,films=f),paths) for _,f in states]
    def mean(values):
        if isinstance(values[0],dict):
            return {k:mean([v[k] for v in values]) for k in values[0]}
        if isinstance(values[0],list):
            return [mean(group) for group in zip(*values,strict=True)]
        return fsum(w*v for (w,_),v in zip(states,values))
    return dict(model=cell["model"],index=cell["index"],
                loads=mean([t["loads"] for t in traces]),outputs=mean([t["outputs"] for t in traces]))


def _trace_state(cell,paths):
    channels,errors,lookup = [],{},{}
    for film in cell["films"]:
        for j,c in enumerate(film["converters"]):
            channels.append(c)
            errors[c["id"]] = [e[j] for e in film["process_radii"]]
            for i,sample in enumerate(c["samples"]):
                key = sample["wavelength_nm"],sample["angle_deg"]
                lookup[c["id"],key] = film,c,i
    optical = _converters(dict(domain=[],converters=channels),errors)
    groups,outputs = {},[]
    for path,shared in _launches(paths,optical[3]):
        if "jones" not in path:
            raise ValueError("give Jones paths with exact wavelengths and angles")
        center,lo,hi = 0,0,0
        for probability,mode in _modes(path):
            visits = []
            route,watts = _coherent(mode,{},{},{},*optical,visits=visits)
            if route is None:
                raise ValueError("missing sampled ray in heating path")
            power = watts*probability
            for name,key,x,y,error in visits[shared:]:
                film,c,i = lookup[name,key]
                if "heat_basis" not in film:
                    raise ValueError("enable heat_basis for each visited device")
                if c["side"]=="rear":
                    x,y = y,x
                bound = sqrt(fsum(abs(z)**2 for z in x+y))+error
                # The two incident fields in a cavity can exceed the launch.
                scale = max(1,bound) if "cavity" in mode else 1
                weights = [w/scale**2 for w in _probe_weights(x,y,1)]
                _add_load(groups,c["device"],film,i,power*scale**2,weights,error/scale,
                          min(1,(bound/scale)**2))
            matrix,_,_ = route[0]
            center += power*fsum(abs(a)**2 for a,_ in matrix)
            a,b = _bounds(route,[])
            lo += power*a
            hi += power*b
        outputs.append(dict(power_W=center,range_W=[lo,hi]))
    return dict(model=cell["model"],index=cell["index"],loads=groups,outputs=outputs)


def trace(*,bundle,paths):
    """Trace selected outputs and count shared incident visits once."""
    data = bundle["data"]
    if data["format"] not in ("process-films-2","process-films-3") or bundle["sha256"]!=_digest(data) or not paths:
        raise ValueError("give intact continuous bundle and Jones paths")
    base = data["base"]
    return dict(id=base["id"],transfer=base["transfer"],kind="simulated",
                cells=[_trace_cell(cell,paths,data) for cell in data["cells"]],
                **_context(data))


if __name__=="__main__":
    request = json.load(sys.stdin)
    if "mixture_rows" in request:
        request["rows"] = request.pop("mixture_rows")
        json.dump(mixture(**request),sys.stdout,allow_nan=False)
        sys.exit(0)
    run = attach if "converters" in request or "observations" in request else plan if "options" in request else read
    if "bundle" in request:
        run = trace if "paths" in request else reheat if "illuminations" in request else replay
    json.dump(run(**request),sys.stdout,allow_nan=False)
