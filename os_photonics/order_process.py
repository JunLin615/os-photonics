"""Sample correlated process errors, then challenge the frozen shortlist."""
from copy import deepcopy
import csv
import io
import json
import math
import sys

from . import order_bank, order_meter
from .rcwa import _real


def _fabricate(solver, geometry, changes, min_width, min_depth):
    result = deepcopy(geometry)
    layers = result["layers"]
    if len(layers)!=len(changes):
        raise ValueError("one perturbation per layer")
    failures = []
    for i,(layer,delta) in enumerate(zip(layers,changes)):
        allowed = {"depth_nm","dx_nm","dy_nm" if solver=="crossed" else "edges_nm"}
        if solver=="crossed":
            allowed.update(("edges_x_nm","edges_y_nm"))
        if set(delta)-allowed:
            raise ValueError("unsupported fabrication parameter")
        depth = _real(layer["thickness_nm"])+_real(delta.get("depth_nm",0),False)
        layer["thickness_nm"] = depth
        if depth < min_depth:
            failures.append(dict(layer=i,thickness_nm=depth))
        dx = _real(delta.get("dx_nm",0),False)
        if solver=="rcwa":
            layer["shift_nm"] = _real(layer.get("shift_nm",0),False)+dx
            segments = layer["segments"]
            offsets = delta.get("edges_nm",[0]*(len(segments)-1))
            if len(offsets)!=len(segments)-1:
                raise ValueError("one offset per internal boundary")
            edges = [0]+[_real(x,False) for x in offsets]+[0]
            widths = [_real(w)+edges[j+1]-edges[j] for j,(w,n) in enumerate(segments)]
            layer["segments"] = [[w,n] for w,(_,n) in zip(widths,segments)]
        else:
            layer["shift_x_nm"] = _real(layer.get("shift_x_nm",0),False)+dx
            layer["shift_y_nm"] = _real(layer.get("shift_y_nm",0),False)+_real(delta.get("dy_nm",0),False)
            widths = []
            for axis, count, period in (("x",len(layer["indices"][0]),result["period_nm"]),
                                        ("y",len(layer["indices"]),result.get("period_y_nm",result["period_nm"]))):
                key = "widths_"+axis+"_nm"
                nominal = layer.get(key, [period/count]*count)
                if len(nominal)!=count or abs(sum(_real(v) for v in nominal)/_real(period)-1)>=1e-12:
                    raise ValueError("partition must span the period")
                shifts = delta.get("edges_"+axis+"_nm")
                if shifts is not None:
                    if len(shifts)!=count-1:
                        raise ValueError("one offset per internal line")
                    edge = [0]+[_real(x,False) for x in shifts]+[0]
                    nominal = layer[key] = [v+edge[k+1]-edge[k] for k,v in enumerate(nominal)]
                widths.extend(nominal)
        if min(widths)<min_width:
            failures.append(dict(layer=i,minimum_element_nm=min(widths)))
    return result, failures


def _check(bank, receiver, lower_W, upper_W):
    if not 0<=_real(lower_W,False)<=_real(upper_W,False):
        raise ValueError("invalid acceptance window")
    def meter(nodes):
        return order_meter.read(dict(bank,nodes=nodes),**receiver)
    fine = meter(bank["nodes"])
    coarse = meter([dict(n,orders=n["coarse"]) for n in bank["nodes"]])
    def accepts(m):
        return lower_W<=m["collected_W"]<=upper_W
    if fine["unresolved_W"] or fine["missing_W"] or accepts(fine)!=accepts(coarse):
        status = "unresolved"
    else:
        status = "pass" if accepts(fine) else "fail"
    return dict(status=status, fine=fine, coarse_W=coarse["collected_W"])


def solve(*, model, designs, scenarios, min_width_nm, min_depth_nm, requirements, holdouts=None):
    """Keep all candidates and numerical failures. Holdouts never alter screening."""
    if not designs or not scenarios or not requirements or model["solver"] not in ("rcwa","crossed"):
        raise ValueError("require designs, scenarios, requirements and known solver")
    for h in holdouts or []:
        if h["kind"] not in ("synthetic","measured","independent_numerical","analytic") or not h["source"].strip():
            raise ValueError("describe holdout origin")
        if h["scenario"] not in scenarios:
            raise ValueError("unknown holdout scenario")
    records, shortlist = {}, []
    for label, geometry in designs.items():
        rows = records[label] = {}
        for name, changes in scenarios.items():
            actual, violations = _fabricate(model["solver"],geometry,changes,
                                            _real(min_width_nm),_real(min_depth_nm))
            if violations:
                rows[name] = dict(status="process_violation",geometry=actual,violations=violations)
                continue
            bank = order_bank.solve(**model,geometry=actual)
            if bank["status"]=="missing_dependency":
                return bank
            checks = [_check(bank,**q) for q in requirements]
            states = [c["status"] for c in checks]
            status = "fail" if "fail" in states else "unresolved" if "unresolved" in states else "pass"
            rows[name] = dict(status=status,bank=bank,checks=checks)
        if all(row["status"]=="pass" for row in rows.values()):
            shortlist.append(label)
    validation = {}
    for label in shortlist:
        validation[label] = []
        for h in holdouts or []:
            bank = records[label][h["scenario"]]["bank"]
            observed = _real(h["observed_W"],False)
            radius = _real(h["tolerance_W"],False)
            if min(observed,radius)<0:
                raise ValueError("negative reading or tolerance")
            check = _check(bank,h["receiver"],max(0,observed-radius),observed+radius)
            validation[label].append(dict(record=h,comparison=check))
    return dict(status="computed",records=records,shortlist=shortlist,validation=validation,
                requirements=requirements,scenarios=scenarios,designs=designs,
                min_width_nm=min_width_nm,min_depth_nm=min_depth_nm,holdouts=holdouts or [],model=model)


def _combination(axes,weights):
    changes = []
    for layers in zip(*axes.values()):
        row = {}
        for key in sorted(set().union(*layers)):
            terms = [(weight,layer[key]) for weight,layer in zip(weights,layers) if key in layer]
            if key.startswith("edges"):
                if len({len(v) for w,v in terms})!=1:
                    raise ValueError("match edge counts across process axes")
                row[key] = [math.fsum(w*_real(x,False) for (w,v),x in zip(terms,col))
                            for col in zip(*(v for w,v in terms))]
            else:
                row[key] = math.fsum(w*_real(v,False) for w,v in terms)
        changes.append(row)
    return changes


def _propagate(coordinates,steps,slopes,low,high):
    # Propagate upper bounds along each grid line in both directions.
    # The resulting minimum of weighted L1 cones tests all pairs.
    labels = {tuple(p[a] for a in slopes):k for k,p in coordinates.items()}
    upper = high.copy()
    for j,axis in enumerate(slopes):
        for sign in (1,-1):
            for point in sorted(labels,key=lambda x:sign*x[j]):
                index = round(point[j]*steps)-sign
                previous = point[:j]+(index/steps,)+point[j+1:]
                if previous in labels:
                    k = labels[point]
                    upper[k] = min(upper[k],upper[labels[previous]]+slopes[axis]/steps)
    conflicts = [k for k in low if low[k]>upper[k]]
    return upper,conflicts


def continuous(*,axes,steps,max_cases,envelopes=None,**job):
    """Cover an affine process box and separate conditional bounds from node evidence."""
    from itertools import product
    if (not axes or type(steps)!=int or steps<1 or type(max_cases)!=int or max_cases<1
            or len({len(v) for v in axes.values()})!=1 or not job["designs"]):
        raise ValueError("provide matching layer directions, positive half-steps and case cap")
    cases = len(job["designs"])*(2*steps+1)**len(axes)
    if cases>max_cases:
        return dict(status="unresolved",reason="case_budget",cases=cases,shortlist=[])
    scenarios,coordinates = {},{}
    for index in product(range(-steps,steps+1),repeat=len(axes)):
        label = ",".join(map(str,index)) if any(index) else "nominal"
        weights = [i/steps for i in index]
        scenarios[label] = _combination(axes,weights)
        coordinates[label] = dict(zip(axes,weights))
    report = solve(scenarios=scenarios,**job)
    if report["status"]!="computed":
        return report
    envelopes = envelopes or {}
    if set(envelopes)-set(job["designs"]):
        raise ValueError("unregistered process envelope")
    results = {}
    for name,records in report["records"].items():
        violations = [k for k,r in records.items() if r["status"]=="process_violation"]
        if violations:
            results[name] = dict(status="fail",violations=violations)
            continue
        bounds = envelopes.get(name,[None]*len(job["requirements"]))
        if len(bounds)!=len(job["requirements"]):
            raise ValueError("one envelope per receiver requirement")
        checks = []
        for i,(window,bound) in enumerate(zip(job["requirements"],bounds)):
            readings = {k:r["checks"][i] for k,r in records.items()}
            if any(r["status"]=="unresolved" for r in readings.values()):
                checks.append(dict(status="unresolved",reason="node_coverage"))
                continue
            values = {k:[r["fine"]["collected_W"],r["coarse_W"]] for k,r in readings.items()}
            sampled = [min(map(min,values.values())),max(map(max,values.values()))]
            check = dict(sampled_W=sampled,status="unresolved")
            checks.append(check)
            if bound is None:
                check.update(reason="missing_envelope")
                continue
            slopes = bound["slope_W"]
            error = _real(bound["error_W"],False)
            if (set(slopes)!=set(axes) or error<0 or not bound["source"].strip()
                    or any(_real(v,False)<0 for v in slopes.values())):
                raise ValueError("attribute nonnegative model error and per-axis power slopes")
            # Either estimate at a node must enclose the physical value within error.
            low = {k:max(v)-error for k,v in values.items()}
            high = {k:min(v)+error for k,v in values.items()}
            upper,conflicts = _propagate(coordinates,steps,slopes,low,high)
            if conflicts:
                check.update(reason="inconsistent_envelope",conflicts=conflicts)
                continue
            radius = math.fsum(slopes.values())/(2*steps)
            interval = [min(low.values())-radius,max(upper.values())+radius]
            a,b = window["lower_W"],window["upper_W"]
            witnesses = [k for k in low if low[k]>b or upper[k]<a]
            passed = a<=interval[0] and interval[1]<=b
            check.update(covered_W=interval,grid_radius_W=radius,witnesses=witnesses,
                         status="fail" if witnesses else "pass" if passed else "unresolved")
        results[name] = dict(status=_decision([c["status"] for c in checks]),checks=checks)
    sampled = report["shortlist"]
    return dict(report,axes=axes,steps=steps,cases=cases,coordinates=coordinates,envelopes=envelopes,
                continuous=results,sampled_shortlist=sampled,
                shortlist=[k for k in sampled if results[k]["status"]=="pass"])


def _patch_layers(geometry,pixel_nm,materials):
    def count(length):
        q = length/pixel_nm
        if not math.isclose(q,round(q),rel_tol=0,abs_tol=1e-10):
            raise ValueError("register all edges, shifts and depths to the finite pixel grid")
        return round(q)
    layers = []
    for layer in geometry["layers"]:
        matrix = layer["indices"]
        widths = []
        for axis,n in zip("xy",(len(matrix[0]),len(matrix))):
            period = geometry.get("period_"+axis+"_nm",geometry["period_nm"])
            cells = list(map(count,layer.get("widths_"+axis+"_nm",[period/n]*n)))
            if min(cells)<1 or sum(cells)!=count(period) or sum(cells)>128:
                raise ValueError("require a common finite grid of 1..128 pixels per axis")
            widths.append(cells)
        shift = [count(layer.get("shift_"+a+"_nm",0)) for a in "xy"]
        pixels = []
        for row,height in zip(matrix,widths[1]):
            line = [materials[name] for name,w in zip(row,widths[0]) for _ in range(w)]
            pixels.extend([line]*height)
        layers.append(dict(indices=pixels,shift_pixels=shift,depth_pixels=count(layer["thickness_nm"])))
    return layers


def patch(report,*,periods,pixel_nm,lines,tolerance_W,missing=None,iterative=None,max_solves=100,support=None,objectives=None,layout=None):
    """Compare the frozen crossed shortlist with finite copies at two voxel pitches."""
    from . import session
    if (report["status"]!="computed" or report["model"]["solver"]!="crossed" or not lines
            or len(periods)!=2 or any(type(x)!=int or x<=0 for x in periods)
            or _real(tolerance_W,False)<0 or type(max_solves)!=int or max_solves<1):
        raise ValueError("require crossed process report, lines, periods, tolerance and solve cap")
    if layout is not None:
        if (len(layout)!=periods[1] or any(len(row)!=periods[0] for row in layout)
                or any(name is not None and name not in report["shortlist"] for row in layout for name in row)
                or not any(name is None for row in layout for name in row)):
            raise ValueError("use a y by x layout of shortlisted names with null sites for the current candidate")
    focused = any("glass_pupil" in line for line in lines)
    if focused:
        required = {"glass_pupil","wavelength_nm","node_index"}
        if (not objectives or any(not isinstance(obj.get("receive"),dict) for obj in objectives.values())
                or any(not required<=set(line)<=required|{"polarization"} for line in lines)):
            raise ValueError("use glass pupils, wavelength, material node index and coherent receivers throughout")
    if objectives is not None:
        allowed = {"side","na","inner_na","azimuth_deg","span_deg","analyzer"}
        if focused:
            allowed.add("receive")
        if (not 1<=len(objectives)<=16 or any(not name.strip() or set(pupil)-allowed
                                              for name,pupil in objectives.items())):
            raise ValueError("give 1..16 named subvoxel power apertures")
        if support is None:
            support = {}
    controls = {"max_cells","panels","azimuth_nodes","feedback_steps","feedback_rtol",
                "quadrature_rtol","rtol","max_iterations","restart"}
    if support is not None and (iterative is not None or set(support)-controls):
        raise ValueError("use subvoxel numerical controls alone with the saved substrate")
    _real(pixel_nm)
    solves = 2*len(lines)*len(report["shortlist"])*len(report["scenarios"])
    if solves>max_solves:
        return dict(status="unresolved",reason="solve_budget",solves=solves)
    job = dict(periods=periods,pixel_nm=pixel_nm,lines=lines,tolerance_W=tolerance_W,
               missing=missing,iterative=iterative,max_solves=max_solves,support=support,objectives=objectives)

    if layout is not None:
        job["layout"] = layout

    def evaluate(bank,line,label):
        geometry = bank["geometry"]
        if focused:
            index = line["node_index"]
            if type(index)!=int or not 0<=index<len(bank["nodes"]):
                raise ValueError("choose a saved bank node for optical constants")
            node = bank["nodes"][index]["input"]
            if node["wavelength_nm"]!=line["wavelength_nm"]:
                raise ValueError("use the material node wavelength for the focused beam")
            periodic = None
        else:
            receiver = dict(lines=[line],axis=[0,0,1],half_angle_deg=180)
            full = order_meter.read(bank,**receiver)
            if full["lines"][0]["status"]!="covered":
                return dict(status="unresolved",reason="periodic_coverage")
            coarse = order_meter.read(dict(bank,nodes=[dict(n,orders=n["coarse"]) for n in bank["nodes"]]),**receiver)
            periodic = [r["deficit_W"] for r in (coarse,full)]
            def key(row):
                return row["wavelength_nm"],row["angle_deg"],row.get("azimuth_deg",0)
            node = next(r["input"] for r in bank["nodes"] if key(r["input"])==key(line))
        host = node.get("incident_n",1)
        substrate = node.get("substrate_n",1)
        if not host<=substrate<=4*host:
            return dict(status="unresolved",reason="unsupported_index_ratio",periodic_W=periodic)
        contact = substrate!=host or support is not None
        if contact and iterative is not None:
            return dict(status="unresolved",reason="iterative_without_interface",periodic_W=periodic)
        model = dict(task="array_patch",operation="finite",source=bank["source"],background_n=host,
                     periods=periods,pixel_nm=pixel_nm,missing=[] if missing is None else missing,
                     layers=_patch_layers(geometry,pixel_nm,node["materials"]),export_models=True,
                     wavelength_nm=line["wavelength_nm"])
        if not focused:
            p = geometry["period_nm"]
            area = p*geometry.get("period_y_nm",p)*math.prod(periods)*1e-18*math.cos(math.radians(line["angle_deg"]))
            model.update(irradiance_W_m2=_real(line["power_W"])/area,
                         **{k:v for k,v in line.items() if k!="power_W"})
        if layout is not None:
            # Apply the same fabrication scenario to every tile. The backend
            # adds local shifts to the nominal layer offsets without wrapping.
            overrides = model["overrides"] = []
            cache = {}
            for y,row in enumerate(layout):
                for x,name in enumerate(row):
                    if name is None:
                        continue
                    if name not in cache:
                        other = report["records"][name][label]["bank"]["geometry"]
                        layers = _patch_layers(other,pixel_nm,node["materials"])
                        def shape(stack):
                            return [(len(r["indices"]),len(r["indices"][0]),r["depth_pixels"]) for r in stack]
                        if shape(layers)!=shape(model["layers"]):
                            raise ValueError("match tile periods and each layer depth across the layout")
                        cache[name] = layers
                    for j,(local,base) in enumerate(zip(cache[name],model["layers"])):
                        shift = [a-b for a,b in zip(local["shift_pixels"],base["shift_pixels"])]
                        overrides.append(dict(at=[x,y,j],indices=local["indices"],shift_pixels=shift))
        if iterative is not None:
            model["iterative"] = iterative
        if contact:
            model["support"] = dict(support or {},n=substrate,gap_nm=0)
        if objectives:
            model["support"]["collections"] = list(objectives.values())
        if focused:
            model["support"].update(glass_pupil=line["glass_pupil"],polarization=line.get("polarization","x"))
        pair = []
        for n in (1,2):
            try:
                pair.append(run(dict(model,subdivision=n))["result"])
            except ValueError as exc:
                if focused and "Focused illumination requires an occupied patch" in str(exc):
                    return dict(status="unresolved",reason="empty_focus",levels=pair,subdivision=n)
                if not contact or "pair outside supported height or lateral span" not in str(exc):
                    raise
                return dict(status="unresolved",reason="interface_span",periodic_W=periodic,
                            levels=pair,subdivision=n)
        result = dict(status="unresolved",periodic_W=periodic,levels=pair)
        if any(r["status"]!="computed" for r in pair):
            return result
        a,b = [r["finite"] for r in pair]
        if objectives:
            if not focused:
                scale = model["irradiance_W_m2"]*1e-18
            selected = result["selected_W"] = {}
            for i,name in enumerate(objectives):
                values = []
                for level in pair:
                    if not level["cubes"]:
                        values.append(0.)
                        continue
                    pupil = level["finite"]["collections"][i]
                    if pupil["status"]!="computed":
                        return dict(result,reason="objective_quadrature",objective=name)
                    if focused:
                        port = level["finite"]["beam"]["receivers"][i]
                        if port["status"]!="computed" or pupil["receive"]["status"]!="computed":
                            return dict(result,reason="port_quadrature",objective=name)
                        values.append(port["signal_W"])
                    else:
                        values.append(scale*pupil["selected_nm2"])
                selected[name] = values
        # Group by original tile and layer so local changes cannot cancel across them.
        change = math.fsum(abs(u-v) for x,y in zip(a["tiles"],b["tiles"])
                           for u,v in zip(x["layer_W"],y["layer_W"]))
        if focused:
            return dict(result,tile_layer_change_W=change,
                        status="within_tolerance" if change<=tolerance_W else "unresolved")
        harmonic = abs(periodic[0]-periodic[1])
        return dict(result,tile_layer_change_W=change,harmonic_change_W=harmonic,
                    finite_minus_periodic_W=b["absorption_W"]-periodic[1],
                    status="within_tolerance" if max(change,harmonic)<=tolerance_W else "unresolved")

    designs = {}
    with session() as run:
        for name in report["shortlist"]:
            scenarios = designs[name] = {}
            for label in report["scenarios"]:
                bank = report["records"][name][label]["bank"]
                results = [evaluate(bank,line,label) for line in lines]
                total = {}
                if all(row["status"]=="within_tolerance" for row in results):
                    total = dict(finite_W=math.fsum(r["levels"][1]["finite"]["absorption_W"] for r in results))
                    if not focused:
                        total["periodic_W"] = math.fsum(r["periodic_W"][1] for r in results)
                scenarios[label] = dict(lines=results,status="within_tolerance" if total else "unresolved",**total)
    process = None
    if "continuous" in report:
        process = {k:report[k] for k in ("axes","steps","coordinates","continuous","envelopes")}
    return dict(status="computed",job=job,solves=solves,designs=designs,process=process)


def rings(report,*,periods,lines,rims,change_W,layout=None,missing=None,max_solves=100,**job):
    """Grow centered guard rings and compare the original device at fixed drive."""
    if (not rims or len(periods)!=2 or any(type(n)!=int or n<1 for n in periods)
            or type(max_solves)!=int or max_solves<1 or _real(change_W,False)<0):
        raise ValueError("require positive periods, rim list, solve cap and nonnegative change tolerance")
    solves = 2*(len(rims)+1)*len(lines)*len(report["shortlist"])*len(report["scenarios"])
    if solves>max_solves:
        return dict(status="unresolved",reason="solve_budget",solves=solves)
    nx,ny = periods
    sizes = [(nx,ny)]
    for rim in rims:
        dx,dy = rim["width"]
        if (set(rim)!={"width","tile"} or any(type(z)!=int or z<0 for z in (dx,dy))
                or not dx+dy or rim["tile"] is not None and rim["tile"] not in report["shortlist"]):
            raise ValueError("use a shortlisted tile or null and nonnegative x,y widths per rim")
        x,y = sizes[-1]
        sizes.append((x+2*dx,y+2*dy))
    if math.prod(sizes[-1])>8192:
        return dict(status="unresolved",reason="tile_budget",sizes=sizes)
    archives = []
    for index,(x,y) in enumerate(sizes):
        if index:
            rim = rims[index-1]
            dx,dy = rim["width"]
            layout = [[rim["tile"]]*x for _ in range(dy)]+[
                [rim["tile"]]*dx+row+[rim["tile"]]*dx for row in layout]+[
                [rim["tile"]]*x for _ in range(dy)]
            missing = [[u+dx,v+dy,*layer] for u,v,*layer in missing or []]
        elif layout is None:
            layout = [[None]*nx for _ in range(ny)]
        # Keep irradiance fixed for plane waves. A focused beam keeps
        # its own total power, phase center and waist across all sizes.
        drive = [line if "glass_pupil" in line else dict(line,power_W=line["power_W"]*(x*y)/(nx*ny))
                 for line in lines]
        archives.append(patch(report,periods=[x,y],lines=drive,layout=layout,
                              missing=missing,max_solves=max_solves,**job))

    def sample(row,x,y):
        if row["status"]!="within_tolerance":
            return None
        first = ((y-ny)//2)*x+(x-nx)//2
        return [[w for j in range(ny) for i in range(nx)
                 for w in level["finite"]["tiles"][first+j*x+i]["layer_W"]]
                for level in row["levels"]]

    def compare(rows):
        core = [sample(row,*size) for row,size in zip(rows,sizes)]
        changes = []
        for i,(a,b) in enumerate(zip(core,core[1:])):
            if a is None or b is None:
                changes.append(dict(status="unresolved",reason="patch"))
                continue
            delta = [math.fsum(abs(u-v) for u,v in zip(left,right)) for left,right in zip(a,b)]
            selected = {k:[abs(u-v) for u,v in zip(rows[i]["selected_W"][k],rows[i+1]["selected_W"][k])]
                        for k in rows[i].get("selected_W",{})}
            worst = max(delta+[v for pair in selected.values() for v in pair])
            changes.append(dict(core_layer_change_W=delta,objective_change_W=selected,
                                status="within_tolerance" if worst<=change_W else "unresolved"))
        return dict(core_layer_W=core,changes=changes)

    designs = {}
    for name in report["shortlist"]:
        groups = designs[name] = {}
        for label in report["scenarios"]:
            columns = zip(*(archive["designs"][name][label]["lines"] for archive in archives))
            groups[label] = [compare(rows) for rows in columns]
    return dict(status="computed",archives=archives,designs=designs,solves=solves,
                sizes=sizes,rims=rims,change_W=change_W)


def _dark_fit(waves,*,standards_csv,limit_A,window_A,tolerance_A):
    """Eliminate independent monochromatic powers and project onto common dark."""
    from fractions import Fraction as F
    from itertools import combinations
    limit = F(str(_real(limit_A)))
    lo,hi = (_real(v,False) for v in window_A)
    if not 0<=lo<=hi<=limit_A or _real(tolerance_A,False)<0:
        raise ValueError("require window within detector range and nonnegative mesh tolerance")
    if standards_csv is None:
        return dict(reason="missing_calibration")
    forms = {w:([(F(0),F(0))],[]) for w in waves}
    left,right = F(0),limit
    cols = "wavelength_nm power_W power_error_W current_A current_error_A".split()
    for r in _csv_rows(standards_csv,cols):
        wave,p,e,i,h = (F(r[k]) for k in cols)
        if min(p,e,h)<0 or wave<=0:
            raise ValueError("give positive wavelength, nonnegative power and error radii")
        if float(wave) not in forms:
            return dict(reason="standard_outside_grid")
        if i+h>limit:
            return dict(reason="possible_reference_overload")
        lower,upper = forms[float(wave)]
        right = min(right,i+h)
        if p+e:
            lower.append(((i-h)/(p+e),-1/(p+e)))
        else:
            left = max(left,i-h)
        if p>e:
            upper.append(((i+h)/(p-e),-1/(p-e)))
    knots = set()
    for lower,upper in forms.values():
        if not upper:
            return dict(reason="missing_gain_standard")
        for a,b in lower:
            for c,d in upper:
                if b>d:
                    right = min(right,(c-a)/(b-d))
                elif b<d:
                    left = max(left,(c-a)/(b-d))
                elif a>c:
                    return dict(reason="inconsistent_standards")
        for family in (lower,upper):
            for (a,b),(c,d) in combinations(family,2):
                if b!=d:
                    knots.add((c-a)/(b-d))
    if left>right:
        return dict(reason="inconsistent_standards")
    # All readout coefficients are nonnegative. At fixed dark only the
    # simultaneous minima and simultaneous maxima of gains are needed.
    points = []
    for dark in sorted(knots|{left,right}):
        if left<=dark<=right:
            gains = [[fn(a+b*dark for a,b in family) for fn,family in zip((max,min),pair)]
                     for pair in forms.values()]
            points.append(dict(dark_A=float(dark),gain_ranges_A_per_W=[
                [float(low),float(high)] for low,high in gains]))
    return dict(wavelengths_nm=list(forms),points=points)


def _blank_power(pair,blank_W,overlap=None,*,wavelength_nm):
    """Bound S+B+2r sqrt(SB), preserving the same blank at both pitches."""
    lo,hi = (_real(v,False) for v in blank_W)
    if not 0<=lo<=hi:
        raise ValueError("require an ordered nonnegative blank power range")
    if overlap is None:
        overlap = [[-1,1],[-1,1]]
    if len(overlap)!=2:
        raise ValueError("require overlap bounds at both pitches")
    x,y = math.sqrt(lo),math.sqrt(hi)
    a,b = map(math.sqrt,pair)
    bounds = []
    for s,(left,right) in zip((a,b),overlap):
        if not -1<=_real(left,False)<=_real(right,False)<=1:
            raise ValueError("normalized real overlap must lie in [-1,1]")
        def power(t,r):
            return (s-t)**2+2*(1+r)*s*t
        z = min(y,max(x,-left*s))
        bounds.append([power(z,left),max(power(x,right),power(y,right))])
    # B cancels. The residual is affine in sqrt(B) for fixed overlaps.
    change = max(abs(pair[0]-pair[1]+2*t*(a*u-b*v))
                 for t in (x,y) for u in overlap[0] for v in overlap[1])
    return bounds,change


def _dark_read(fit,row,name,waves,blank,*,limit_A,window_A,tolerance_A,standards_csv=None):
    if "reason" in fit or row["status"]!="within_tolerance":
        return dict(status="unresolved",reason=fit.get("reason","patch"))
    pairs = [line["selected_W"][name] for line in row["lines"]]
    power = [([[p,p] for p in pair],abs(pair[0]-pair[1])) for pair in pairs] if blank is None else [
        _blank_power(pair,**spec) for pair,spec in zip(pairs,blank)]
    currents = [[],[]]
    changes = []
    for point in fit["points"]:
        by_wave = dict(zip(fit["wavelengths_nm"],point["gain_ranges_A_per_W"]))
        for end in (0,1):
            gains = [by_wave[w][end] for w in waves]
            for pitch,result in enumerate(currents):
                result.append(point["dark_A"]+math.fsum(g*p[pitch][end] for g,(p,_) in zip(gains,power)))
            changes.append(math.fsum(g*delta for g,(_,delta) in zip(gains,power)))
    bounds = [[min(c),max(c)] for c in currents]
    low,high = min(map(min,bounds)),max(map(max,bounds))
    lo,hi = window_A
    result = dict(status="unresolved",current_ranges_A=bounds,mesh_change_max_A=max(changes))
    result["total_ranges_W"] = [p for p,_ in power]
    result["total_mesh_max_W"] = [delta for _,delta in power]
    if high>limit_A:
        result.update(reason="possible_overload")
    elif max(changes)>tolerance_A:
        result.update(reason="mesh")
    elif lo<=low and high<=hi:
        result.update(status="pass")
    elif low>hi or high<lo:
        result.update(status="fail")
    return result


def _contrast(values,fits,waves,*,coefficients,window_A,tolerance_A):
    """Sequential aperture measurements with the same detector and standards."""
    lo,hi = (_real(x,False) for x in window_A)
    if (not coefficients or any(_real(c,False)==0 for c in coefficients.values())
            or lo>hi or _real(tolerance_A,False)<0):
        raise ValueError("require nonzero contrast coefficients, ordered window and mesh tolerance")
    if any("reason" in values[k] for k in coefficients):
        return dict(status="unresolved",reason="channel")
    fit = fits[next(iter(coefficients))]
    # Combine all terms at a wavelength before optimizing its one gain.
    dark_factor = math.fsum(coefficients.values())
    currents = [[],[]]
    for pitch,result in enumerate(currents):
        terms = []
        for w in fit["wavelengths_nm"]:
            terms.append([math.fsum(c*values[k]["total_ranges_W"][i][pitch][side if c>0 else 1-side]
                                    for k,c in coefficients.items() for i,wave in enumerate(waves) if wave==w)
                          for side in (0,1)])
        for point in fit["points"]:
            for side,fn in enumerate((min,max)):
                result.append(dark_factor*point["dark_A"]+math.fsum(
                    fn(t[side]*g for g in gain) for t,gain in zip(terms,point["gain_ranges_A_per_W"])))
    bounds = [[min(x),max(x)] for x in currents]
    low,high = min(map(min,bounds)),max(map(max,bounds))
    mesh = math.fsum(abs(c)*values[k]["mesh_change_max_A"] for k,c in coefficients.items())
    status = "unresolved"
    if mesh<=tolerance_A:
        if lo<=low and high<=hi:
            status = "pass"
        elif low>hi or high<lo:
            status = "fail"
    return dict(status=status,current_ranges_A=bounds,mesh_bound_A=mesh)


def _finite_holdouts(designs,channels,contrasts,holdouts_csv):
    """Compare frozen readout ranges with separately attributed observations."""
    required = {"channels":channels,"contrasts":contrasts}
    groups = {d:{(group,key):[] for group,specs in required.items() for key in specs}
              for d in designs}
    columns = "design scenario group name observed_A tolerance_A kind source".split()
    for record in _csv_rows(holdouts_csv,columns):
        d,label,group,key = (record[k] for k in columns[:4])
        observed,tol = (_real(float(record[k]),False) for k in columns[4:6])
        if (d not in groups or label not in designs[d]["scenarios"] or (group,key) not in groups[d]
                or record["kind"] not in ("measured","synthetic","independent_numerical","analytic")
                or tol<0):
            raise ValueError("require registered holdout, provenance and nonnegative tolerance")
        spec = required[group][key]
        item = designs[d]["scenarios"][label][group][key]
        result = dict(record=record,status="unresolved")
        groups[d][group,key].append(result)
        if "reason" in item:
            result["reason"] = item["reason"]
            continue
        if item.get("mesh_change_A",item.get("mesh_bound_A",0))>spec["tolerance_A"]:
            result["reason"] = "mesh"
            continue
        ranges = item.get("current_ranges_A")
        values = [v for pair in ranges for v in pair] if ranges else item["current_A"]
        low,high = min(values)-observed,max(values)-observed
        result.update(residual_A=[low,high])
        if -tol<=low and high<=tol:
            result.update(status="pass")
        elif high < -tol or low>tol:
            result.update(status="fail")
    output = {}
    for d,groups_by_key in groups.items():
        missing = [[g,k] for (g,k),rows in groups_by_key.items() if not rows]
        comparisons = [r for rows in groups_by_key.values() for r in rows]
        states = [r["status"] for r in comparisons]+["unresolved"]*len(missing)
        output[d] = dict(status=_decision(states),missing=missing,comparisons=comparisons)
    return output


def _phase_range(terms,gains,half):
    """Extrema of sum g_j (a_j + b_j cos(t) + c_j sin(t)) on a common arc."""
    if half==0:
        return [math.fsum((a+b)*g[end if a+b>=0 else 1-end]
                          for (a,b,_),g in zip(terms,gains)) for end in (0,1)]
    cuts = {-half,half}
    for a,b,c in terms:
        size = math.hypot(b,c)
        if size and abs(a)<=size:
            peak = math.atan2(c,b)
            delta = math.acos(-a/size)
            for root in (peak-delta,peak+delta):
                t = math.remainder(root,math.tau)
                if -half<t<half:
                    cuts.add(t)
    grid = sorted(cuts)
    def value(coeff,t):
        a,b,c = coeff
        return a+b*math.cos(t)+c*math.sin(t)
    out = []
    for low,high in zip(grid,grid[1:]):
        for end in (0,1):
            weights = [g[end if value(term,(low+high)/2)>=0 else 1-end] for g,term in zip(gains,terms)]
            total = [math.fsum(w*x for w,x in zip(weights,col)) for col in zip(*terms)]
            peak = math.atan2(total[2],total[1])
            out.extend(value(total,t) for t in (low,high,peak,math.remainder(peak+math.pi,math.tau))
                       if low<=t<=high)
    return [min(out),max(out)]


def _reference_delay(waves,*,reference_nm,delay_fs,gdd_fs2,steps):
    """Return reference phase slopes and a common rectangular sampling grid."""
    reference = _real(reference_nm)
    if len(steps)!=2 or any(type(n)!=int or n<1 for n in steps):
        raise ValueError("give positive integer subdivisions for delay and dispersion")
    axes = []
    for values,n in zip((delay_fs,gdd_fs2),steps):
        lo,hi = (_real(v,False) for v in values)
        if hi<lo:
            raise ValueError("order reference delay and dispersion intervals")
        axes.append((lo,(hi-lo)/n,n if hi>lo else 0))
    slopes = {}
    for wave in waves:
        dw = math.tau*299.792458*(1/_real(wave)-1/reference)
        slopes[wave] = (dw,dw**2/2)
    return slopes,axes


def _delay_range(terms,gains,half,waves,delay):
    """Enclose all phases by interpolating at fixed gains and common offset."""
    if delay is None:
        return _phase_range(terms,gains,half)
    slopes,((a,h,n),(b,k,m)) = delay
    rates = [slopes[w] for w in waves]
    # Tensor linear interpolation error, using |d²/dt² cos(rt)| <= r².
    pad = math.fsum(g[1]*math.hypot(x,y)*((h*r)**2+(k*s)**2)/8
                    for (_,x,y),g,(r,s) in zip(terms,gains,rates))
    low,high = math.inf,-math.inf
    for i in range(n+1):
        for j in range(m+1):
            shifted = []
            for (offset,x,y),(r,s) in zip(terms,rates):
                phase = (a+i*h)*r+(b+j*k)*s
                u,v = math.cos(phase),math.sin(phase)
                shifted.append([offset,x*u+y*v,y*u-x*v])
            lo,hi = _phase_range(shifted,gains,half)
            low,high = min(low,lo),max(high,hi)
    return [low-pad,high+pad]


def _phase_read(row,waves,half,fit,coefficients,*,delay=None,window_A,tolerance_A,limit_A=None,standards_csv=None):
    """Use the same unknown oscillator phase across lines, frames and meshes."""
    lo,hi = (_real(v,False) for v in window_A)
    if lo>hi or _real(tolerance_A,False)<0 or any(_real(c,False)==0 for c in coefficients.values()):
        raise ValueError("require ordered current window, mesh tolerance and nonzero weights")
    if "reason" in fit or row["status"]!="within_tolerance":
        return dict(status="unresolved",reason=fit.get("reason","patch"))
    pitch = []
    for j in (0,1):
        terms = []
        for w in fit["wavelengths_nm"]:
            terms.append([math.fsum(c*line["harmonics_W"][key][j][k]
                                    for key,c in coefficients.items()
                                    for line,wave in zip(row["lines"],waves) if wave==w)
                          for k in range(3)])
        pitch.append(terms)
    diff = [[u-v for u,v in zip(a,b)] for a,b in zip(*pitch)]
    dark = math.fsum(coefficients.values())
    ranges = [[],[]]
    changes = []
    for point in fit["points"]:
        gains = point["gain_ranges_A_per_W"]
        def bounds_at(terms):
            return _delay_range(terms,gains,half,fit["wavelengths_nm"],delay)
        for acc,terms in zip(ranges,pitch):
            acc.extend(dark*point["dark_A"]+v for v in bounds_at(terms))
        changes.extend(map(abs,bounds_at(diff)))
    bounds = [[min(r),max(r)] for r in ranges]
    low,high = min(map(min,bounds)),max(map(max,bounds))
    result = dict(status="unresolved",current_ranges_A=bounds,mesh_bound_A=max(changes))
    if limit_A is not None and high>limit_A:
        result["reason"] = "possible_overload"
    elif max(changes)>tolerance_A:
        result["reason"] = "mesh"
    elif lo<=low and high<=hi:
        result["status"] = "pass"
    elif low>hi or high<lo:
        result["status"] = "fail"
    return result


def _reference_settings(lines,modes,frames):
    import cmath
    settings = {}
    for name,spec in frames.items():
        if (set(spec)!={"objective","output","references"} or spec["objective"] not in modes
                or spec["output"] not in ("plus","minus") or len(spec["references"])!=len(lines)):
            raise ValueError("require focused objective, plus or minus output, and references for each line")
        refs = []
        for line,ref in zip(lines,spec["references"]):
            if (set(ref)!={"wavelength_nm","reference_sqrt_W","phase_rad"} or
                    ref["wavelength_nm"]!=line["wavelength_nm"] or len(ref["reference_sqrt_W"])!=2):
                raise ValueError("register each reference amplitude and phase at its line wavelength")
            z = complex(*(_real(v,False) for v in ref["reference_sqrt_W"]))
            refs.append((1 if spec["output"]=="plus" else -1)*z*cmath.exp(1j*_real(ref["phase_rad"],False)))
        settings[name] = modes.index(spec["objective"]),refs

    return settings


def invert_frames(*, frames, observations, response, limit_A, source, kind):
    """Estimate complex mode amplitudes from phase-stepped currents on one detector."""
    import numpy as np

    if (not frames or set(frames)!=set(observations) or not source.strip()
            or kind not in ("synthetic","measured","analytic","independent_numerical")):
        raise ValueError("register matching frames and attributed current observations")
    objective = next(iter(frames.values()))["objective"]
    waves = [_real(line["wavelength_nm"]) for line in response]
    gains = [_real(line["A_per_W"]) for line in response]
    if (not waves or len(set(waves))!=len(waves) or not isinstance(objective,str)
            or not objective.strip() or any(set(line)!={"wavelength_nm","A_per_W"} for line in response)):
        raise ValueError("give one gain per distinct wavelength and one objective")
    settings = _reference_settings(response,[objective],frames)
    limit = _real(limit_A)
    names = list(frames)
    design,offset,values,errors,fit,overload = [],[],[],[],[],[]
    for name in names:
        data = observations[name]
        if (set(data)-{"current_A","error_A","holdout"} or type(data.get("holdout",False)) is not bool):
            raise ValueError("give frame current, positive absolute error and optional holdout flag")
        current = _real(data["current_A"],False)
        error = _real(data["error_A"])
        if current+error>limit and not data.get("holdout",False):
            overload.append(name)
        values.append(current)
        errors.append(error)
        fit.append(not data.get("holdout",False))
        _,refs = settings[name]
        offset.append(math.fsum(g*abs(r)**2/2 for g,r in zip(gains,refs)))
        design.append([1.]+[g*v for g,r in zip(gains,refs) for v in (r.real,r.imag)])

    # Fit one common intercept (dark + half of gain-weighted signal power).
    # Subtract only known local-oscillator power before inversion.
    out = dict(source=source,kind=kind,frames=frames,observations=observations,
               response=response,limit_A=limit,objective=objective,status="unresolved")
    if overload:
        return dict(out,reason="possible_overload",channels=overload)
    if not any(fit):
        raise ValueError("require training observations")
    X = np.array(design)
    y = np.array(values)-offset
    e = np.array(errors)
    train = np.array(fit)
    weights = e[train].min()/e[train]
    matrix = X[train]*weights[:,None]
    scale = np.linalg.norm(matrix,axis=0)
    scale[scale==0] = 1
    u,s,vh = np.linalg.svd(matrix/scale,full_matrices=False)
    rank = int((s>s[0]*max(matrix.shape)*np.finfo(float).eps).sum())
    out.update(rank=rank,unknowns=X.shape[1],scaled_singular_values=s.tolist())
    if rank<X.shape[1]:
        return dict(out,reason="rank_deficient")
    inverse = ((vh.T/s)@u.T)*weights/scale[:,None]
    estimate = inverse@y[train]
    radius = abs(inverse)@e[train]
    signals = []
    for i,w in enumerate(waves):
        pair = slice(1+2*i,3+2*i)
        signals.append(dict(wavelength_nm=w,signal_sqrt_W=estimate[pair].tolist(),
                            component_error_sqrt_W=radius[pair].tolist()))
    predicted = X@estimate+offset
    # Propagate the same training errors through the residual, including
    # subtraction of that sample for training rows. Holdouts are independent.
    rows = {}
    column = 0
    for i,name in enumerate(names):
        if not fit[i] and values[i]+errors[i]>limit:
            rows[name] = dict(holdout=True,reason="possible_overload",predicted_A=float(predicted[i]))
            continue
        projection = X[i]@inverse
        if fit[i]:
            projection[column] -= 1
            column += 1
        bound = abs(projection)@e[train]+(0 if fit[i] else e[i])
        rows[name] = dict(predicted_A=float(predicted[i]),residual_A=float(predicted[i]-values[i]),
                          residual_error_A=float(bound),holdout=not fit[i])
    return dict(out,status="computed",signals=signals,intercept_A=float(estimate[0]),
                intercept_error_A=float(radius[0]),comparisons=rows)


def _reference_ports(job,frames,channels):
    """Replay both balanced outputs using a new external local oscillator."""
    modes = list(job["objectives"])
    if (set(frames)-set(channels) or set(frames)&set(modes) or
            not all("glass_pupil" in line for line in job["lines"])):
        raise ValueError("register separate frame channel names for focused modes")
    settings = _reference_settings(job["lines"],modes,frames)

    def extend(row):
        if row["status"]!="within_tolerance":
            return row
        lines = []
        for i,line in enumerate(row["lines"]):
            selected = dict(line["selected_W"])
            harmonics = {}
            for name,(j,refs) in settings.items():
                selected[name] = []
                harmonics[name] = []
                for level in line["levels"]:
                    port = level["finite"]["beam"]["receivers"][j]
                    signal = complex(*port["signal_sqrt_W"])
                    product = signal*refs[i].conjugate()
                    harmonics[name].append([(abs(signal)**2+abs(refs[i])**2)/2,product.real,product.imag])
                    power = abs(signal+refs[i])**2/2
                    selected[name].append(_real(power,False))
            lines.append(dict(line,selected_W=selected,harmonics_W=harmonics))
        return dict(row,lines=lines)
    return extend


def photocurrent(report,*,channels,source,kind,background=None,contrasts=None,envelopes=None,holdouts_csv=None,frames=None,phase_halfwidth_rad=None,reference_delay=None):
    """Read independent objective currents from a two-pitch finite patch archive."""
    if (report["status"]!="computed" or not channels or not source.strip()
            or kind not in ("synthetic","measured","fitted")):
        raise ValueError("require attributed calibration and a computed patch report")
    job = report["job"]
    frames = {} if frames is None else frames
    if not job.get("objectives") or set(channels)-set(job["objectives"])-set(frames):
        raise ValueError("unregistered objective")
    extend = _reference_ports(job,frames,channels) if frames else None
    waves = [line["wavelength_nm"] for line in job["lines"]]
    background = {} if background is None else background
    if background and any("glass_pupil" in line for line in job["lines"]):
        raise ValueError("focused modes already include the coherent interface background")
    if set(background)-set(channels) or any([b["wavelength_nm"] for b in specs]!=waves
                                            for specs in background.values()):
        raise ValueError("match blank powers to channel and illumination order")
    fits = {name:_dark_fit(waves,**spec) for name,spec in channels.items() if "standards_csv" in spec}
    half = phase_halfwidth_rad
    if half is not None and (not 0<_real(half,False)<=math.pi or set(frames)!=set(channels) or set(fits)!=set(frames)):
        raise ValueError("use raw standards for all frame channels and a phase halfwidth in (0,pi]")
    delay = None
    if reference_delay is not None:
        if set(frames)!=set(channels) or set(fits)!=set(frames):
            raise ValueError("reference delay requires raw standards and frame channels")
        delay = _reference_delay(waves,**reference_delay)
        if half is None:
            half = 0
    contrasts = {} if contrasts is None else contrasts
    for spec in contrasts.values():
        keys = spec["coefficients"]
        if (not keys or set(keys)-set(fits)
                or len({(channels[k]["standards_csv"],channels[k]["limit_A"]) for k in keys})!=1):
            raise ValueError("use the same raw detector standards and limit across a contrast")
    def read(row,name,*,dark_A,response,window_A,tolerance_A):
        lo,hi = (_real(v,False) for v in window_A)
        if (not 0<=lo<=hi or _real(dark_A,False)<0 or _real(tolerance_A,False)<0
                or [r["wavelength_nm"] for r in response]!=waves
                or any(_real(r["A_per_W"],False)<0 for r in response)):
            raise ValueError("match passive response to line order and give a nonnegative current window")
        if row["status"]!="within_tolerance":
            return dict(status="unresolved",reason="patch")
        if name in background:
            indices = list(range(len(waves)))
            gains = [[g["A_per_W"]]*2 for g in response]
            fit = dict(wavelengths_nm=indices,points=[dict(dark_A=dark_A,gain_ranges_A_per_W=gains)])
            return _dark_read(fit,row,name,indices,background[name],limit_A=math.inf,
                              window_A=window_A,tolerance_A=tolerance_A)
        signals = [[w*g["A_per_W"] for w in line["selected_W"][name]]
                   for line,g in zip(row["lines"],response)]
        currents = [dark_A+math.fsum(column) for column in zip(*signals)]
        delta = math.fsum(abs(a-b) for a,b in signals)
        status = "unresolved"
        if delta<=tolerance_A:
            if min(currents)>=lo and max(currents)<=hi:
                status = "pass"
            elif min(currents)>hi or max(currents)<lo:
                status = "fail"
        return dict(status=status,signals_A=signals,current_A=currents,mesh_change_A=delta)

    process = report.get("process")
    if envelopes is not None and (not process or set(envelopes)-set(report["designs"])):
        raise ValueError("use finite patches from continuous and registered design envelopes")
    if process:
        coords,check = _current_checker(process)
    designs = {}
    for design,scenarios in report["designs"].items():
        rows = {}
        for label,row in scenarios.items():
            if extend:
                row = extend(row)
            if half is not None:
                values = {k:_phase_read(row,waves,half,fits[k],{k:1},delay=delay,**spec) for k,spec in channels.items()}
                signed = {}
                for k,spec in contrasts.items():
                    keys = spec["coefficients"]
                    if any("reason" in values[key] for key in keys):
                        signed[k] = dict(status="unresolved",reason="channel")
                    else:
                        signed[k] = _phase_read(row,waves,half,fits[next(iter(keys))],delay=delay,**spec)
            else:
                values = {k:(_dark_read(fits[k],row,k,waves,background.get(k),**c) if k in fits else read(row,k,**c))
                          for k,c in channels.items()}
                signed = {k:_contrast(values,fits,waves,**spec) for k,spec in contrasts.items()}
            states = [v["status"] for v in (*values.values(),*signed.values())]
            rows[label] = dict(status=_decision(states),channels=values,contrasts=signed)
        designs[design] = dict(status=_decision([v["status"] for v in rows.values()]),scenarios=rows)
        if process:
            model = (envelopes or {}).get(design,{})
            checks = {}
            states = [process["continuous"][design]["status"]]
            for group,specs in (("channels",channels),("contrasts",contrasts)):
                checks[group] = {}
                if set(model.get(group,{}))-set(specs):
                    raise ValueError("unregistered reading envelope")
                for key,spec in specs.items():
                    samples = {}
                    for label,r in rows.items():
                        item = r[group][key]
                        span = None
                        mesh = item.get("mesh_change_A",item.get("mesh_bound_A",0))
                        if "reason" not in item and mesh<=spec["tolerance_A"]:
                            v = item.get("current_ranges_A")
                            currents = [x for pair in v for x in pair] if v else item["current_A"]
                            span = {key:[min(currents),max(currents)]}
                        samples[label] = dict(sampled_A=span)
                    bound = model.get(group,{}).get(key)
                    value = (check(samples,key,spec["window_A"],bound) if set(samples)==set(coords)
                             else dict(status="unresolved",reason="incomplete_lattice"))
                    checks[group][key] = value
                    states.append(value["status"])
            entry = designs[design]
            entry.update(sampled_status=entry["status"],continuous=checks,status=_decision(states))
    accepted = [k for k,v in designs.items() if v["status"]=="pass"]
    validation = _finite_holdouts(designs,channels,contrasts,holdouts_csv) if holdouts_csv is not None else {}
    return dict(status="computed",designs=designs,channels=channels,source=source,kind=kind,
                holdouts_csv=holdouts_csv,validation=validation,
                accepted_with_holdouts=[k for k in accepted if validation.get(k,{}).get("status")=="pass"],
                objectives=job["objectives"],lines=job["lines"],fits=fits,background=background,
                contrasts=contrasts,process=process,envelopes=envelopes,accepted=accepted,frames=frames,
                phase_halfwidth_rad=phase_halfwidth_rad,reference_delay=reference_delay)


def _decision(states):
    if "fail" in states:
        return "fail"
    return "pass" if states and all(s=="pass" for s in states) else "unresolved"


def _window(readout, key, interval):
    low,high = (_real(x,False) for x in interval)
    if low>high or key not in ("positive_A","negative_A","sum_A","difference_A"):
        raise ValueError("require ordered bounds on a split detector reading")
    if readout["status"]=="overload":
        return "fail"
    if readout["status"]!="within_tolerance":
        return "unresolved"
    a,b = _sampled(readout,key)
    if low<=a and b<=high:
        return "pass"
    if b<low or a>high:
        return "fail"
    return "unresolved"


def _sampled(readout,key):
    levels = [readout]+([readout["original"]] if "original" in readout else [])
    endpoints = [x for mesh in levels for r in [mesh,*mesh.get("probes",{}).values()]
                 for level in ("readings","coarse") for x in _range(r,level,key)]
    return [min(endpoints),max(endpoints)]


def _range(readout,level,key):
    if "bounds" in readout:
        return readout["bounds"][level][key]
    return [readout[level][key]]


def disk(*,edges_K,radial,sectors):
    """Equal-area midpoint rings in each user-defined annulus, full azimuth."""
    edges = [0]+[_real(x) for x in edges_K]
    if (len(edges)<2 or any(a>=b for a,b in zip(edges,edges[1:]))
            or any(type(x)!=int or x<1 for x in (radial,sectors))):
        raise ValueError("require increasing positive outer radii and positive integer counts")
    nodes = []
    for a,b in zip(edges,edges[1:]):
        delta = (b*b-a*a)/radial
        for i in range(radial):
            r = math.sqrt(a*a+(i+.5)*delta)
            for j in range(sectors):
                phi = 2*math.pi*j/sectors
                nodes.append(dict(K=[r*math.cos(phi),r*math.sin(phi)],weight_K2=math.pi*delta/sectors))
    return nodes


def _disk_size(*,edges_K,radial,sectors,tolerance_A):
    if any(type(v)!=int or v<1 or v%2 for v in (radial,sectors)):
        raise ValueError("require even positive counts for independent halving")
    edges = [0]+[_real(x) for x in edges_K]
    if any(a>=b for a,b in zip(edges,edges[1:])):
        raise ValueError("require increasing positive radii")
    if len(edges_K)<2 or _real(tolerance_A,False)<0:
        raise ValueError("give at least two rings and a nonnegative comparison tolerance")
    return len(edges_K)*radial*sectors


def _disks(*,edges_K,radial,sectors,tolerance_A):
    options = dict(edges_K=edges_K,radial=radial,sectors=sectors)
    fine = disk(**options)
    return dict(full=fine,cutoff=fine[:-radial*sectors],
                radial=disk(**dict(options,radial=radial//2)),
                azimuth=disk(**dict(options,sectors=sectors//2)))


def _coverage(bank):
    propagating,evanescent = [],[]
    for n in bank["nodes"]:
        (evanescent if n["q"][1] else propagating).append(n["weight_K2"])
    return dict(wavelength_nm=bank["registration"]["wavelength_nm"],nodes=len(bank["nodes"]),
                propagating_K2=math.fsum(propagating),evanescent_K2=math.fsum(evanescent),
                max_sample_K=max(math.hypot(*n["K"]) for n in bank["nodes"]))


def _compare(full,probes,tolerance_A):
    """Retain each alternate solve and test signed shifts including calibrated endpoints."""
    status = full["status"]
    shifts = {}
    for name,r in probes.items():
        if r["status"]!=full["status"]:
            status = "unresolved"
        if r["readings"] is None or full["readings"] is None:
            continue
        changes = shifts[name] = {}
        for level in ("readings","coarse"):
            changes[level] = {}
            for k,value in full[level].items():
                values = [value-r[level][k]]
                if "vertex_readings" in full:
                    values = [a[level][k]-b[level][k] for a,b in zip(full["vertex_readings"],r["vertex_readings"])]
                elif "bounds" in full:
                    values.extend(x-y for x,y in zip(_range(full,level,k),_range(r,level,k)))
                changes[level][k] = values
                if max(map(abs,values))>tolerance_A:
                    status = "unresolved"
    return dict(full,status=status,full_status=full["status"],probes=probes,shifts_A=shifts)


def _split(face):
    from itertools import product
    d = face["pitch_nm"]/2
    cells = [dict(c,center_nm=[x+s*d/2 for x,s in zip(c["center_nm"],sign)])
             for c in face["cells"] for sign in product((-1,1),repeat=3)]
    return dict(face,cells=cells,pitch_nm=d)


def octants(report):
    """Reindex the optical powers for replay with collection resolved inside each cell."""
    if report["status"]!="computed" or not report.get("mesh") or "parent_distribution" in report:
        raise ValueError("require the original two-pitch arrays archive")
    detector = deepcopy(report["detector"])
    for line in detector["lines"]:
        for side,face in zip("RT",("front","rear")):
            line[face] = _split(line[face])
            rows = line["calibration"][side]
            line["calibration"][side] = [dict(deepcopy(rows[i//8]),center_nm=c["center_nm"])
                                         for i,c in enumerate(line[face]["cells"])]

    def index(saved,refined):
        if "missing_knots_nm" in saved:
            return saved
        lines = []
        for j,line in enumerate(saved["lines"]):
            raw = line["optical"]
            optical = dict(status=raw["status"])
            if "faces" in raw:
                faces = optical["faces"] = {}
                for side in "RT":
                    source = raw["faces"][side]
                    powers = faces[side] = {}
                    for k in ("cell_absorbed_W","coarse_cell_absorbed_W"):
                        watts = source[k]
                        values = source["octant_"+k] if refined else [x/8 for x in watts for _ in range(8)]
                        face = "front" if side=="R" else "rear"
                        if len(values)!=8*len(watts) or len(values)!=len(detector["lines"][j][face]["cells"]):
                            raise ValueError("incomplete octant archive")
                        powers[k] = list(values)
            lines.append(dict(optical=optical,calibration=dict(wavelength_nm=line["calibration"]["wavelength_nm"])))
        out = dict(lines=lines)
        if "probes" in saved:
            out["probes"] = {k:index(v,refined) for k,v in saved["probes"].items()}
        if "original" in saved:
            out["original"] = index(saved["original"],False)
        return out

    designs = {}
    for name,d in report["designs"].items():
        scenarios = {k:dict(readout=index(v["readout"],True)) for k,v in d["scenarios"].items()}
        designs[name] = dict(optical=d["optical"],scenarios=scenarios)
    return dict(status="computed",parent_distribution="uniform",process=report.get("process"),mesh=deepcopy(report["mesh"]),designs=designs,
                detector=detector,quadrature=deepcopy(report["quadrature"]))


def _halved(table,*,front,rear,**settings):
    """Split every cube into octants and sum watts before applying parent calibration."""
    from . import order_near
    result = order_near.bilateral(table,front=_split(front),rear=_split(rear),**settings)
    for face in result.get("faces",{}).values():
        for key in ("cell_absorbed_W","coarse_cell_absorbed_W"):
            values = face["octant_"+key] = face[key]
            face[key] = [math.fsum(values[i:i+8]) for i in range(0,len(values),8)]
    return result


def _mesh_compare(full,original,mesh):
    status = full["status"] if full["status"]==original["status"] else "unresolved"
    probes = {}
    for name,refined in {"full":full,**full.get("probes",{})}.items():
        parent = original if name=="full" else original["probes"][name]
        if parent["readings"] is None or refined["readings"] is None:
            status = "unresolved"
            continue
        comparison = _compare(refined,{"original":parent},mesh["tolerance_A"])
        if comparison["status"]!=status:
            status = "unresolved"
        delta = {}
        for key in ("cell_absorbed_W","coarse_cell_absorbed_W"):
            delta[key] = math.fsum(abs(a-b) for x,y in zip(refined["lines"],parent["lines"])
                                   for side in "RT" for a,b in zip(x["optical"]["faces"][side][key],
                                                                   y["optical"]["faces"][side][key]))
        if max(delta.values())>mesh["tolerance_W"]:
            status = "unresolved"
        probes[name] = dict(change_W=delta,shifts_A=comparison["shifts_A"]["original"])
    return dict(full,status=status,refined_status=full["status"],original=original,mesh_change=probes)


def estimate(report,*,quadrature,detector,mesh=None):
    """Upper counts for the shortlist, before allocating disk nodes or starting workers."""
    cases = len(report["shortlist"])*len(report["scenarios"])*len(detector["lines"])
    if "disk" in quadrature:
        if set(quadrature)!={"disk"}:
            raise ValueError("choose disk controls or explicit R and T nodes")
        points = 3*_disk_size(**quadrature["disk"])  # two faces, 1.5 times the full disk
        probes = 4
    else:
        points = sum(len(quadrature[k]) for k in "RT")
        probes = 1
    if mesh is not None:
        if (set(mesh)!={"tolerance_W","tolerance_A","max_unknowns"}
                or type(mesh["max_unknowns"])!=int or mesh["max_unknowns"]<1
                or min(_real(mesh[k],False) for k in ("tolerance_W","tolerance_A"))<0):
            raise ValueError("require positive mesh dimension cap and nonnegative watt and ampere tolerances")
    return dict(weyl_solves=2*cases*points,linear_solves=2*cases*probes*(2 if mesh else 1),
                worker_sessions=2*cases,
                unknowns=(8 if mesh else 1)*max(3*sum(len(line[f]["cells"]) for f in ("front","rear"))
                             for line in detector["lines"]))


def arrays(report, *, grid, quadrature, detector, required, holdouts, errors=None,max_weyl_solves=None,mesh=None):
    """Rebuild the bilateral instrument for each frozen, fabricated crossed grating."""
    from . import order_near
    from .rcwa import np
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (report["status"]!="computed" or not report["model"].get("exterior_fields")
            or not required or not detector["lines"]):
        raise ValueError("require a crossed exterior report, detector lines and current windows")
    for row in holdouts:
        if (row["scenario"] not in report["scenarios"] or not row["source"].strip()
                or row["kind"] not in ("analytic","independent_numerical","synthetic","measured")
                or _real(row["tolerance_A"],False)<0):
            raise ValueError("require attributed current evidence at a process scenario")
    if any("return_bank" in line[face] for line in detector["lines"] for face in ("front","rear")):
        raise ValueError("return banks must be computed per manufactured geometry")

    budget = estimate(report,quadrature=quadrature,detector=detector,mesh=mesh)
    if mesh and budget["unknowns"]>mesh["max_unknowns"]:
        return dict(status="unresolved",estimate=budget,mesh=mesh,accepted=[])
    if max_weyl_solves is not None:
        if type(max_weyl_solves)!=int or max_weyl_solves<0:
            raise ValueError("require nonnegative integer solve cap")
        if budget["weyl_solves"]>max_weyl_solves:
            return dict(status="unresolved",estimate=budget,max_weyl_solves=max_weyl_solves,accepted=[])
    disks = None
    if "disk" in quadrature and report["shortlist"]:
        disks = _disks(**quadrature["disk"])

    def evaluate(bank):
        table = order_near.reduce_grid(bank,**grid)
        lines = [dict(line,front=dict(line["front"]),rear=dict(line["rear"])) for line in detector["lines"]]
        missing = [line["wavelength_nm"] for line in lines if line["wavelength_nm"] not in grid["knots_nm"]]
        if missing:
            return dict(status="unresolved",missing_knots_nm=missing)

        def measure(refined):
            solver = _halved if refined else order_near.bilateral
            result = order_near._band(solver,table,**dict(detector,lines=lines))
            result = result if errors is None else order_near.calibrate(result,**errors)
            result["coverage"] = [{face:_coverage(line[face]["return_bank"]) for face in ("front","rear")}
                                  for line in lines]
            return result

        # Batch all transverse solves in one session per face and wavelength.
        # The cutoff and azimuth checks reuse subsets of the full disk.
        if disks:
            unique = {tuple(n["K"]):n for nodes in disks.values() for n in nodes}
        records = []
        for line in lines:
            for side,face in zip("RT",("front","rear")):
                nodes = list(unique.values()) if disks else quadrature[side]
                bank = order_near.weyl_bank(table,wavelength_nm=line["wavelength_nm"],side=side,
                                            nodes=nodes,both=True)
                line[face]["return_bank"] = bank
                if disks:
                    records.append((bank,{tuple(n["K"]):n for n in bank["nodes"]}))
        def level(refined):
            if not disks:
                return measure(refined)
            outputs = {}
            for name,nodes in disks.items():
                for bank,lookup in records:
                    bank["nodes"] = [dict(lookup[tuple(n["K"])],weight_K2=n["weight_K2"]) for n in nodes]
                outputs[name] = measure(refined)
            full = outputs.pop("full")
            return _compare(full,outputs,quadrature["disk"]["tolerance_A"])

        original = level(False)
        return _mesh_compare(level(True),original,mesh) if mesh else original

    designs = {}
    for name in report["shortlist"]:
        checks = report["validation"][name]
        if [c["record"] for c in checks]!=report["holdouts"]:
            raise ValueError("incomplete optical evidence")
        optical = _decision([c["comparison"]["status"] for c in checks])
        scenarios = {}
        for key in report["scenarios"]:
            record = report["records"][name][key]
            if record["status"]!="pass":
                raise ValueError("inconsistent shortlist")
            readout = evaluate(record["bank"])
            windows = {k:_window(readout,k,v) for k,v in required.items()}
            scenarios[key] = dict(readout=readout,windows=windows,status=_decision(list(windows.values())))
        evidence = []
        for row in holdouts:
            observed = _real(row["observed_A"],False)
            radius = row["tolerance_A"]
            readout = scenarios[row["scenario"]]["readout"]
            status = _window(readout,row["reading"],[observed-radius,observed+radius])
            evidence.append(dict(record=row,status=status))
        validation = _decision([e["status"] for e in evidence])
        system = _decision([s["status"] for s in scenarios.values()])
        designs[name] = dict(optical=optical,current=validation,system=system,
                             scenarios=scenarios,comparisons=evidence,
                             status=_decision([optical,validation,system]))
    process = None
    if "continuous" in report:
        process = {k:report[k] for k in ("axes","steps","coordinates","continuous","envelopes")}
    return dict(status="computed",process=process,estimate=budget,mesh=mesh,designs=designs,grid=grid,quadrature=quadrature,detector=detector,
                required=required,holdouts=holdouts,errors=errors,accepted=[k for k,v in designs.items() if v["status"]=="pass"])


def _csv_rows(text,columns):
    reader = csv.DictReader(io.StringIO(text),strict=True)
    if sorted(reader.fieldnames or [])!=sorted(columns):
        raise ValueError("require columns "+",".join(columns))
    for row in reader:
        if None in row or any(not v or not v.strip() for v in row.values()):
            raise ValueError("require complete CSV rows")
        yield row


def reference(report,*,source,kind,dark_csv,cells_csv,positive_limit_A,negative_limit_A):
    """Enclose passive collection from isolated-cell exposures and independent gains."""
    if (report["status"]!="computed" or not source.strip() or kind not in ("synthetic","measured")):
        raise ValueError("require attributed isolated-cell standards and computed array archive")
    from fractions import Fraction
    raw = dict(source=source,kind=kind,dark_csv=dark_csv,cells_csv=cells_csv,
               positive_limit_A=positive_limit_A,negative_limit_A=negative_limit_A)
    limits = [_real(positive_limit_A),_real(negative_limit_A)]
    channels = ("positive_A","negative_A")
    def exact(token):
        _real(float(token),False)
        return Fraction(token)
    def box(row,k):
        mid = exact(row[k])
        radius = exact(row[k+"_error"])
        if radius<0:
            raise ValueError("negative reference radius")
        return mid-radius,mid+radius
    def intersect(pairs):
        return max(x for x,y in pairs),min(y for x,y in pairs)
    def center(pair):
        a,b = pair
        return float((a+b)/2)
    def radius(pair):
        return float((pair[1]-pair[0])/2)
    def unresolved(reason,**kw):
        return dict(status="unresolved",reason=reason,raw=raw,**kw)
    current = "positive_A positive_A_error negative_A negative_A_error"
    dark = list(_csv_rows(dark_csv,current.split()))
    if not dark:
        return unresolved("missing_dark")
    zeros = [intersect([box(r,key) for r in dark]) for key in channels]
    if any(not 0<=lo<=hi<=Fraction(str(limit)) for (lo,hi),limit in zip(zeros,limits)):
        return unresolved("inconsistent_or_out_of_range_dark")
    settings = dict(source=source,kind=kind)
    errors = dict(settings,positive_A=radius(zeros[0]),negative_A=radius(zeros[1]),lines=[])
    batch = dict(positive=dict(dark_A=center(zeros[0]),limit_A=limits[0]),
                 negative=dict(dark_A=center(zeros[1]),limit_A=limits[1]),errors=errors,calibrations=[])
    standards = {}
    columns = ("wavelength_nm side x_nm y_nm distance_nm absorbed_W absorbed_W_error "
               "A_per_absorbed_W A_per_absorbed_W_error "+current).split()
    for row in _csv_rows(cells_csv,columns):
        xyz = tuple(_real(float(row[k]),False) for k in ("x_nm","y_nm","distance_nm"))
        key = (_real(float(row["wavelength_nm"])),row["side"],xyz)
        standards.setdefault(key,[]).append(row)
    for line in report["detector"]["lines"]:
        wave = line["wavelength_nm"]
        calibration = dict(settings,wavelength_nm=wave,R=[],T=[])
        uncertainty = dict(wavelength_nm=wave,R=[],T=[])
        for side,face in zip("RT",("front","rear")):
            for cell in line[face]["cells"]:
                xyz = cell["center_nm"]
                rows = standards.pop((wave,side,tuple(xyz)),[])
                location = dict(wavelength_nm=wave,side=side,center_nm=xyz)
                if not rows:
                    return unresolved("missing_reference",**location)
                gain = intersect([box(r,"A_per_absorbed_W") for r in rows])
                if not 0<gain[0]<=gain[1]:
                    return unresolved("inconsistent_or_nonpositive_gain",**location)
                fractions = [[(0,1)],[(0,1)]]
                for row in rows:
                    p,q = box(row,"absorbed_W")
                    if p<=0:
                        return unresolved("nonpositive_reference_power",**location)
                    for i,k in enumerate(channels):
                        lo,hi = box(row,k)
                        a,b = zeros[i]
                        if hi>Fraction(str(limits[i])):
                            return unresolved("possible_reference_overload",**location)
                        fractions[i].append((max(0,lo-b)/(q*gain[1]),(hi-a)/(p*gain[0])))
                (a,b),(c,d) = map(intersect,fractions)
                if a>b or c>d or a+c>1:
                    return unresolved("inconsistent_or_nonpassive_collection",**location)
                # Marginal projection onto the simplex puts the midpoint inside it.
                intervals = [(a,min(b,1-c)),(c,min(d,1-a))]
                calibration[side].append(dict(center_nm=xyz,A_per_absorbed_W=center(gain),
                                              collection=list(map(center,intervals))))
                uncertainty[side].append(dict(center_nm=xyz,A_per_absorbed_W=radius(gain),
                                              collection=list(map(radius,intervals))))
        batch["calibrations"].append(calibration)
        errors["lines"].append(uncertainty)
    if standards:
        raise ValueError("unregistered reference cell or wavelength")
    return dict(status="computed",raw=raw,batch=batch)


def _intersection(equations):
    """Exact unique solution of a square rational system, or None."""
    matrix = [list(row)+[rhs] for row,rhs in equations]
    for j in range(len(matrix)):
        pivot = next((i for i in range(j,len(matrix)) if matrix[i][j]),None)
        if pivot is None:
            return None
        matrix[j],matrix[pivot] = matrix[pivot],matrix[j]
        row = matrix[j] = [v/matrix[j][j] for v in matrix[j]]
        for i,r in enumerate(matrix):
            if i!=j and r[j]:
                matrix[i] = [v-r[j]*w for v,w in zip(r,row)]
    return [r[-1] for r in matrix]


def _moving_split(mask,maps,readings,t,scale,key):
    """Intersect one rotating segment with the residual current polygon."""
    from fractions import Fraction
    from itertools import product
    lo,hi = mask[key]
    dark = maps[0][0]
    if any(d!=dark for d,f in maps):
        raise ValueError("varying split needs a common dark pair")
    fixed = {}
    normals = {(1,0),(0,1)}
    for other,(a,b) in mask.items():
        if other==key or not b:
            continue
        pair = maps[0][1][other][1:]
        if any(f[other][1:]!=pair for d,f in maps):
            raise ValueError("varying split needs anchor-independent responses in remaining illuminated cells")
        fixed[other] = pair
        if a!=b and any(pair):
            normals.add((pair[1],-pair[0]))
    # Divide the reading rectangle minus dark by the positive monitor.
    # Its swept convex hull has axis edges and potentially radial edges.
    corners = list(product(*[(mid-d-r,mid-d+r) for (mid,r),d in zip(readings,dark)]))
    if scale and scale[0]!=scale[1]:
        normals.update((y,-x) for x,y in corners if x or y)
    polygon = [(x/s,y/s) for x,y in corners for s in (scale or [1])]
    constraints = []
    for x,y in sorted(normals):
        for sign in (-1,1):
            u,v = sign*x,sign*y
            minimum = min(u*a+v*b for a,b in polygon)
            for other,(a,b) in fixed.items():
                c = u*a+v*b
                minimum -= c*mask[other][int(c>=0)]
            values = [u*f[key][1]+v*f[key][2] for _,f in maps]
            if t is not None:
                values = [s*w for s in (1-t,t) for w in values]
            constraints.append((values,minimum))
    if not lo and all(m<=0 for _,m in constraints):
        return  # Zero watts works at every mixture.
    yield from _eliminate_scale(constraints,lo,hi)


def _eliminate_scale(constraints,lo,hi):
    """Project out one positive multiplier, possibly with no positive floor."""
    from fractions import Fraction
    lower,upper = [],[]
    for values,target in constraints:
        if not target:
            yield [-v for v in values],-target
        else:
            (upper if target>0 else lower).append([v/target for v in values])
    if lo:
        for a in lower:
            yield a,1/lo
    for b in upper:
        yield [-v for v in b],-1/hi
    for a in lower:
        for b in upper:
            yield [v-w for v,w in zip(a,b)],Fraction(0)


def _illumination_planes(mask,maps,readings,t,scale,relax=False):
    """Separate a two-contact power zonotope from the reading rectangle."""
    from fractions import Fraction
    normals = {(1,0),(0,1)}
    for key,(lo,hi) in mask.items():
        if lo==hi:
            continue
        directions = {a/(a+b) for _,f in maps for _,a,b in [f[key]] if a+b}
        if len(directions)>1 and not relax:
            yield from _moving_split(mask,maps,readings,t,scale,key)
            return
        for p in directions:
            normals.add((1-p,-p))
    # Require max projected signal >= min projected reading for each
    # oriented facet normal of the Minkowski difference (also for segments).
    constraints = []
    for x,y in sorted(normals):
        for sign in (-1,1):
            axis = (sign*x,sign*y)
            target = sum(c*(mid-(maps[0][0][i] if scale else 0))-abs(c)*rad
                         for i,(c,(mid,rad)) in enumerate(zip(axis,readings)))
            values = []
            for dark,f in maps:
                v = Fraction(0) if scale else sum(a*b for a,b in zip(axis,dark))
                for key,(lo,hi) in mask.items():
                    c = sum(a*b for a,b in zip(axis,f[key][1:]))
                    v += c*(hi if c>=0 else lo)
                values.append(v)
            if t is not None:
                values = [s*v for s in (1-t,t) for v in values]
            if scale:
                constraints.append((values,target))
            else:
                yield [-v for v in values],-target
    if scale:
        yield from _eliminate_scale(constraints,*scale)


def _frozen_masks(report,raw,alternatives):
    """Union feasible trajectories for discrete, time-invariant map choices."""
    choices = raw["fixed_choices"]
    if not isinstance(choices,dict) or not choices:
        raise ValueError("require named fixed anchor choices")
    options = [[base,*group] for base,group in zip(raw["anchors"],alternatives)]
    jobs = {k:v for k,v in raw.items() if k not in ("fixed_choices","alternatives")}
    result = dict(raw=raw,systems=0,excluded=[],choice=[],weights=[],
                  anchor_index=list(range(len(options))))
    if raw["drift"] is not None:
        result["trajectories"] = []
    if "split_steps" in raw:
        result.update(bounds="outer",choice_evidence={})
    joint = []
    for name,indices in choices.items():
        if (not name.strip() or len(indices)!=len(options) or
                any(type(i)!=int or not 0<=i<len(group) for group,i in zip(options,indices))):
            raise ValueError("select one valid map per family for each named choice")
        jobs["anchors"] = [group[i] for group,i in zip(options,indices)]
        jobs["max_systems"] = raw["max_systems"]-result["systems"]
        if jobs["max_systems"]<1:
            return dict(status="unresolved",reason="system_budget",raw=raw,stopped_at=name)
        fit = masks(report,**jobs)
        result["systems"] += fit.get("systems",0)
        if fit.get("reason")=="inconsistent_masks":
            result["excluded"].append(name)
        elif fit["status"]!="computed":
            return dict(fit,raw=raw,stopped_at=name,systems=result["systems"])
        else:
            if "split_steps" in raw:
                result["choice_evidence"][name] = {k:fit[k] for k in ("witness","power_boxes","retained_boxes")}
            result["choice"].extend([name]*len(fit["weights"]))
            result["weights"].extend(fit["weights"])
            if "trajectories" in result:
                result["trajectories"].extend(fit["trajectories"])
            joint.extend(fit["batch"]["joint"])
    if not joint:
        return dict(result,status="unresolved",reason="inconsistent_masks")
    return dict(result,status="computed",batch=dict(joint=joint))


def _fixed_path(planes,family,ends,steps,budget,verify=None):
    """Cover a shared affine map parameter by rational outer polytopes."""
    from fractions import Fraction
    from itertools import combinations
    n = len(family)
    m = max(family)+1
    size = m*ends
    indices = [[i+j*n for i,k in enumerate(family) if k==g] for j in range(ends) for g in range(m)]
    simplex = [([Fraction(int(i//m==j)) for i in range(size)],Fraction(1)) for j in range(ends)]
    positive = [([Fraction(-int(i==j)) for i in range(size)],Fraction(0)) for j in range(size)]
    # First n*ends inequalities are expanded nonnegativity constraints.
    rows = [(tuple((a[g[0]],a[g[-1]]-a[g[0]]) for g in indices),b)
            for a,b in planes[n*ends:]]
    per = math.comb(size+len(rows),size-ends)
    if steps*per>budget:
        return dict(reason="system_budget",systems=steps*per)

    def lift(x,p):
        return tuple(w*t for g,w in zip(indices,x) for t in ((1-p,p) if len(g)==2 else (1,)))
    def dot(a,x):
        return sum(u*v for u,v in zip(a,x))

    hull = set()
    cells = []
    witness = None
    systems = 0
    for i in range(steps):
        low,high = Fraction(i,steps),Fraction(i+1,steps)
        # Weights are nonnegative, so relaxing each coefficient to its
        # smallest endpoint contains every trajectory in the parameter cell.
        outer = positive+[([a+d*(low if d>=0 else high) for a,d in row],b) for row,b in rows]
        found = False
        for active in combinations(outer,size-ends):
            systems += 1
            x = _intersection([*simplex,*active])
            if x is None or any(dot(a,x)>b for a,b in outer):
                continue
            found = True
            hull.update((lift(x,low),lift(x,high)))
            if witness is None:
                # Fix family weights and solve for one common parameter.
                lo,hi = low,high
                for row,b in rows:
                    offset,slope = map(lambda a:dot(a,x),zip(*row))
                    if slope>0:
                        hi = min(hi,(b-offset)/slope)
                    elif slope<0:
                        lo = max(lo,(b-offset)/slope)
                    elif offset>b:
                        break
                else:
                    if lo<=hi:
                        if verify is not None:
                            # The supporting planes may use different powers
                            # for each map. Recheck the actual joint split.
                            t = verify(lift(x,lo),lift(x,hi))
                            if t is None:
                                continue
                            lo += t*(hi-lo)
                        witness = dict(parameter=str(lo),weights=list(map(str,lift(x,lo))))
        if found:
            cells.append([str(low),str(high)])
    result = dict(systems=systems,parameter_cover=cells,witness=witness)
    if not hull:
        return dict(result,reason="inconsistent_masks")
    if witness is None and verify is None:
        return dict(result,reason="no_verified_trajectory")
    return dict(result,vertices=hull,bounds="outer")


def _split_masks(planes,simplex,maps,exposures,steps,budget,family,fixed_steps):
    """Cover nonlinear power/response products by local convex supports."""
    from fractions import Fraction
    from itertools import combinations,product
    n = len(maps)
    dim = n*len(simplex)-len(simplex)
    varying = [(i,key) for i,(mask,*_) in enumerate(exposures) for key,(lo,hi) in mask.items()
               if lo<hi and len({a/(a+b) for _,f in maps for _,a,b in [f[key]] if a+b})>1]
    cells = 1
    for _ in varying:
        cells *= steps
        if cells>budget:
            return dict(reason="system_budget",minimum_systems=cells)
    def dot(a,b):
        return sum(v*w for v,w in zip(a,b))
    def feasible(x):
        # Recheck with one physical segment per illuminated cell and exact
        # facet normals for this trajectory, using the original intervals.
        for mask,readings,t,scale in exposures:
            w = x if t is None else [(1-t)*a+t*b for a,b in zip(x,x[n:])]
            dark = [dot(w,c) for c in zip(*(d for d,_ in maps))]
            factors = {k:[dot(w,c) for c in zip(*(f[k] for _,f in maps))] for k in mask}
            if any(a[0]>b for a,b in _illumination_planes(mask,[(dark,factors)],readings,None,scale)):
                return False
        return True

    def verify(left,right):
        # Try segment alignment with the target. Exact for a common
        # split and fixed dark, a secant guess when dark also varies.
        candidates = {Fraction(0),Fraction(1,2),Fraction(1)}
        for mask,readings,t,_ in exposures:
            for key in mask:
                cross = []
                for x in (left,right):
                    w = x if t is None else [(1-t)*a+t*b for a,b in zip(x,x[n:])]
                    u,v = [mid-dot(w,c) for (mid,_),c in zip(readings,zip(*(d for d,_ in maps)))]
                    a,b = [dot(w,c) for c in zip(*(f[key][1:] for _,f in maps))]
                    cross.append(u*b-v*a)
                if cross[0]*cross[1]<0:
                    candidates.add(cross[0]/(cross[0]-cross[1]))
        for t in sorted(candidates):
            if feasible([(1-t)*a+t*b for a,b in zip(left,right)]):
                return t

    cover = set()
    systems = retained = 0
    hull = set()
    witness = None
    boxes = [dict(mask) for mask,*_ in exposures]
    for bins in product(range(steps if varying else 1),repeat=len(varying)):
        for (i,key),j in zip(varying,bins):
            lo,hi = exposures[i][0][key]
            h = (hi-lo)/steps
            boxes[i][key] = lo+j*h,lo+(j+1)*h
        outer = list(planes)
        for box,(_,readings,t,scale) in zip(boxes,exposures):
            outer.extend(_illumination_planes(box,maps,readings,t,scale,relax=True))
        if fixed_steps is not None:
            path = _fixed_path(outer,family,len(simplex),fixed_steps,budget-systems,
                               verify)
            systems += path["systems"]
            if systems>budget:
                return dict(reason="system_budget",minimum_systems=systems)
            if "vertices" in path:
                retained += 1
                hull.update(path["vertices"])
                cover.update(map(tuple,path["parameter_cover"]))
                witness = witness or path["witness"]
            continue
        systems += math.comb(len(outer),dim)
        if systems>budget:
            return dict(reason="system_budget",minimum_systems=systems)
        vertices = set()
        for active in combinations(outer,dim):
            x = _intersection([*simplex,*active])
            if x is not None and all(dot(a,x)<=b for a,b in outer):
                vertices.add(tuple(x))
        if vertices:
            retained += 1
            hull.update(vertices)
            if witness is None:
                center = tuple(sum(col)/len(vertices) for col in zip(*vertices))
                witness = next((list(map(str,x)) for x in [center,*sorted(vertices)] if feasible(x)),None)
    result = dict(systems=systems,power_boxes=cells,retained_boxes=retained)
    if fixed_steps is not None:
        result["parameter_cover"] = [list(c) for c in sorted(cover,key=lambda c:Fraction(c[0]))]
    elif witness is not None:
        witness = dict(weights=witness)
    if not hull:
        return dict(result,reason="inconsistent_masks")
    if witness is None:
        return dict(result,reason="no_verified_trajectory")
    return dict(result,vertices=hull,bounds="outer",witness=witness)


def masks(report,*,source,kind,anchors,powers_csv,currents_csv,max_systems=10000,drift=None,power_scale=None,alternatives=None,fixed_choices=None,fixed_steps=None,split_steps=None):
    """Intersect mixed-illumination standards with a convex family of whole detectors."""
    from fractions import Fraction
    from itertools import combinations
    if (report["status"]!="computed" or not source.strip() or kind not in ("synthetic","measured")
            or not anchors or type(max_systems)!=int or max_systems<1):
        raise ValueError("require attributed standards, anchor maps and positive system budget")
    raw = dict(source=source,kind=kind,anchors=anchors,powers_csv=powers_csv,
               currents_csv=currents_csv,max_systems=max_systems,drift=drift,
               power_scale=power_scale,alternatives=alternatives)
    if alternatives is None:
        alternatives = [[] for _ in anchors]
    if len(alternatives)!=len(anchors):
        raise ValueError("provide one list of alternate maps per anchor")
    if split_steps is not None:
        if type(split_steps)!=int or split_steps<1:
            raise ValueError("use positive split_steps")
        raw["split_steps"] = split_steps
    if fixed_steps is not None:
        if (fixed_choices is not None or type(fixed_steps)!=int or fixed_steps<1 or
                not any(alternatives) or any(len(g)>1 for g in alternatives)):
            raise ValueError("use positive fixed_steps and one affine alternative per varying family without fixed_choices")
        raw["fixed_steps"] = fixed_steps
    if fixed_choices is not None:
        raw["fixed_choices"] = fixed_choices
        return _frozen_masks(report,raw,alternatives)
    family = [i for i,group in enumerate(alternatives) for _ in range(1+len(group))]
    anchors = [a for base,group in zip(anchors,alternatives) for a in [base,*group]]
    def unresolved(reason,**kw):
        return dict(status="unresolved",reason=reason,raw=raw,**kw)
    def exact(value):
        _real(float(value),False)
        return Fraction(str(value))
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    detector = report["detector"]
    contacts = ("positive","negative")
    limits = [exact(_real(anchors[0][k]["limit_A"])) for k in contacts]
    maps = []
    for anchor in anchors:
        if set(anchor)!={"positive","negative","calibrations"} or len(anchor["calibrations"])!=len(detector["lines"]):
            raise ValueError("use point calibrations covering every line")
        dark = [exact(_real(anchor[k]["dark_A"],False)) for k in contacts]
        if (any(not 0<=v<=limit for v,limit in zip(dark,limits))
                or limits!=[exact(_real(anchor[k]["limit_A"])) for k in contacts]):
            raise ValueError("match limits and require dark within range")
        factors = {}
        for line,cal in zip(detector["lines"],anchor["calibrations"]):
            wave = line["wavelength_nm"]
            if cal["wavelength_nm"]!=wave:
                raise ValueError("match anchor wavelength")
            for side,face in zip("RT",("front","rear")):
                cells = line[face]["cells"]
                if len(cal[side])!=len(cells):
                    raise ValueError("match all anchor cells")
                for cell,row in zip(cells,cal[side]):
                    key = wave,side,tuple(cell["center_nm"])
                    a,b = (exact(_real(x,False)) for x in row["collection"])
                    gain = exact(_real(row["A_per_absorbed_W"],False))
                    if (key in factors or cell["center_nm"]!=row["center_nm"]
                            or min(a,b,gain)<0 or a+b>1):
                        raise ValueError("require unique registered passive anchor cells")
                    factors[key] = [gain,a*gain,b*gain]
        maps.append((dark,factors))

    powers = {}
    columns = "exposure wavelength_nm side x_nm y_nm distance_nm absorbed_W".split()
    intervals = "absorbed_W_error" in (csv.DictReader(io.StringIO(powers_csv)).fieldnames or [])
    exposures = []
    if split_steps is not None and not intervals:
        raise ValueError("split_steps requires absorbed_W_error")
    if intervals:
        columns.append("absorbed_W_error")
    for r in _csv_rows(powers_csv,columns):
        mask = powers.setdefault(r["exposure"],{})
        key = float(r["wavelength_nm"]),r["side"],tuple(float(r[k]) for k in ("x_nm","y_nm","distance_nm"))
        w = exact(r["absorbed_W"])
        if key not in maps[0][1] or key in mask or w<0:
            raise ValueError("require unique registered mask cells and nonnegative absorbed power")
        if intervals:
            e = exact(r["absorbed_W_error"])
            if e<0:
                raise ValueError("negative absorbed power error")
            mask[key] = max(Fraction(0),w-e),w+e
        else:
            mask[key] = w
    n = len(maps)
    if not powers:
        raise ValueError("require at least one exposure")
    if power_scale is not None:
        if set(power_scale)!=set(powers) or any(d!=maps[0][0] for d,f in maps):
            raise ValueError("require scale bounds per exposure and a common dark pair")
    ends = 1 if drift is None else 2
    size = n*ends
    planes = [([Fraction(-int(i==j)) for j in range(size)],Fraction(0)) for i in range(size)]
    simplex = [([Fraction(int(i//n==j)) for i in range(size)],Fraction(1)) for j in range(ends)]
    cols = "exposure positive_A positive_A_error negative_A negative_A_error".split()
    def time(value):
        t = exact(value)
        if not 0<=t<=1:
            raise ValueError("exposure and readout times must be within the drift interval")
        return t
    if drift is not None:
        if set(drift)!={"max_change","at"} or len(drift["max_change"])!=len(alternatives):
            raise ValueError("require one weight drift cap per anchor and a readout time")
        at = time(drift["at"])
        for j,value in enumerate(drift["max_change"]):
            limit = exact(value)
            if not 0<=limit<=1:
                raise ValueError("weight drift cap must lie between zero and one")
            unit = [Fraction(int(i==j)) for i in family]
            neg = [-x for x in unit]
            planes.extend([(unit+neg,limit),(neg+unit,limit)])
        cols.append("time")
    for row in _csv_rows(currents_csv,cols):
        if row["exposure"] not in powers:
            raise ValueError("unknown or duplicate exposure")
        mask = powers.pop(row["exposure"])
        readings = []
        joint = []
        if power_scale is not None:
            lower,upper = map(exact,power_scale[row["exposure"]])
            if not 0<lower<=upper:
                raise ValueError("require positive ordered illumination factors")
        for i,k in enumerate(contacts):
            mid,rad = exact(row[k+"_A"]),exact(row[k+"_A_error"])
            if rad<0:
                raise ValueError("negative current error")
            if mid+rad>limits[i]:
                return unresolved("possible_reference_overload",exposure=row["exposure"])
            if intervals:
                readings.append((mid,rad))
                continue
            values = [sum((w*f[key][1+i] for key,w in mask.items()),Fraction(0))
                      +(dark[i] if power_scale is None else 0) for dark,f in maps]
            if drift is not None:
                t = time(row["time"])
                values = [scale*v for scale in (1-t,t) for v in values]
            if power_scale is None:
                planes.extend([(values,mid+rad),([-v for v in values],rad-mid)])
                continue
            dark = maps[0][0][i]
            lo,hi = max(0,mid-rad-dark),mid+rad-dark
            joint.append((lo,hi,values))
            planes.extend([(values,hi/lower),([-v for v in values],-lo/upper)])
        if intervals:
            t = time(row["time"]) if drift is not None else None
            scale = (lower,upper) if power_scale is not None else None
            if split_steps is not None:
                exposures.append((mask,readings,t,scale))
            else:
                planes.extend(_illumination_planes(mask,maps,readings,t,scale))
            continue
        # Eliminate the shared scale. Each lower bound must fit both upper bounds.
        # Cross multiplication also covers zero channel response without division.
        for (lo,_,x),(_,hi,y) in zip(joint,reversed(joint)):
            planes.append(([lo*b-hi*a for a,b in zip(x,y)],Fraction(0)))
    if powers:
        raise ValueError("pair each mask with one exposure reading")
    evidence = dict(anchor_index=family)
    if fixed_steps is not None or split_steps is not None:
        if split_steps is None:
            path = _fixed_path(planes,family,ends,fixed_steps,max_systems)
        else:
            path = _split_masks(planes,simplex,maps,exposures,split_steps,max_systems,family,fixed_steps)
        if "reason" in path:
            return unresolved(**path)
        count = path.pop("systems")
        vertices = path.pop("vertices")
        evidence.update(path)
    else:
        count = math.comb(len(planes),size-ends)
        if count>max_systems:
            return unresolved("system_budget",systems=count)
        vertices = set()
        for active in combinations(planes,size-ends):
            x = _intersection([*simplex,*active])
            if x is not None and all(dot(a,x)<=b for a,b in planes):
                vertices.add(tuple(x))
        if not vertices:
            return unresolved("inconsistent_masks",systems=count)

    def mix(weights):
        out = deepcopy(anchors[0])
        for i,k in enumerate(contacts):
            out[k]["dark_A"] = float(dot(weights,[d[i] for d,f in maps]))
        for cal in out["calibrations"]:
            cal.update(source=source,kind="fitted")
            for side in "RT":
                for row in cal[side]:
                    key = cal["wavelength_nm"],side,tuple(row["center_nm"])
                    gain,a,b = [dot(weights,c) for c in zip(*(f[key] for d,f in maps))]
                    row.update(A_per_absorbed_W=float(gain),
                               collection=[float(a/gain),float(b/gain)] if gain else [0,0])
        return out
    ordered = sorted(vertices)
    if drift is not None:
        evidence["trajectories"] = [dict(start=list(map(str,x[:n])),end=list(map(str,x[n:]))) for x in ordered]
        ordered = [[(1-at)*a+at*b for a,b in zip(x[:n],x[n:])] for x in ordered]
    return dict(status="computed",raw=raw,systems=count,**evidence,weights=[list(map(str,x)) for x in ordered],
                batch=dict(joint=[mix(x) for x in ordered]))


def _joint_readout(raw,detector,joint):
    if not joint or any("errors" in c or "joint" in c for c in joint):
        raise ValueError("expect nonempty joint point maps")
    rows = [_recompute(raw,detector,**c) for c in joint]
    if rows[0]["readings"] is None:
        return rows[0]
    levels = ("readings","coarse")
    values = [{level:r[level] for level in levels} for r in rows]
    bounds = {}
    for level in levels:
        bounds[level] = {}
        for k in rows[0][level]:
            v = [r[level][k] for r in rows]
            bounds[level][k] = [min(v),max(v)]
    # Different overloaded contacts at opposite vertices may admit a feasible interior.
    status = "unresolved"
    if all(r["status"]=="within_tolerance" for r in rows):
        status = "within_tolerance"
    elif all(r["status"]=="overload" for r in rows) and any(all(r["overload"][j] for r in rows) for j in (0,1)):
        status = "overload"
    return dict(rows[0],status=status,bounds=bounds,vertex_readings=values)


def _evidence(report,batches,holdouts_csv):
    columns = "batch design scenario reading observed_A tolerance_A kind source".split()
    rows = []
    for row in _csv_rows(holdouts_csv,columns):
        row.update(observed_A=_real(float(row["observed_A"]),False),
                   tolerance_A=_real(float(row["tolerance_A"]),False))
        design = report["designs"].get(row["design"])
        if (row["batch"] not in batches or not design or row["scenario"] not in design["scenarios"]
                or row["kind"] not in ("analytic","independent_numerical","synthetic","measured")
                or row["tolerance_A"]<0):
            raise ValueError("unknown batch, design, scenario or invalid current evidence")
        rows.append(row)
    return rows


def _recompute(raw,detector,**batch):
    if set(batch)=={"joint"}:
        if "missing_knots_nm" in raw:
            return raw
        return _joint_readout(raw,detector,batch["joint"])
    return _point_readout(raw,detector,**batch)


def _point_readout(raw,detector,*,positive,negative,calibrations,errors=None):
    from . import order_near
    if "missing_knots_nm" in raw:
        return raw
    if not len(raw["lines"])==len(calibrations)==len(detector["lines"]):
        raise ValueError("match calibration to all spectral lines")
    saved = iter(raw["lines"])
    def reuse(table,*,wavelength_nm,**kwargs):
        line = next(saved)
        if line["calibration"]["wavelength_nm"]!=wavelength_nm:
            raise ValueError("optical archive line mismatch")
        return line["optical"]
    lines = [dict(line,calibration=c) for line,c in zip(detector["lines"],calibrations)]
    result = order_near._band(reuse,None,**dict(detector,lines=lines,positive=positive,negative=negative))
    return result if errors is None else order_near.calibrate(result,**errors)


def replay(report,*,batches,holdouts_csv,required):
    """Apply replacement calibrations and design-specific holdouts to trusted arrays output."""
    if report["status"]!="computed" or not batches or not required:
        raise ValueError("require arrays output, calibration batches and current windows")
    rows = _evidence(report,batches,holdouts_csv)
    outputs = {}
    for batch,cal in batches.items():
        designs = {}
        for name,design in report["designs"].items():
            scenarios = {}
            for key,record in design["scenarios"].items():
                raw = record["readout"]
                def level(saved):
                    result = _recompute(saved,report["detector"],**cal)
                    if "disk" in report["quadrature"] and "missing_knots_nm" not in saved:
                        if set(saved["probes"])!={"cutoff","radial","azimuth"}:
                            raise ValueError("incomplete disk probes")
                        probes = {k:_recompute(v,report["detector"],**cal) for k,v in saved["probes"].items()}
                        return _compare(result,probes,report["quadrature"]["disk"]["tolerance_A"])
                    return result
                result = level(raw)
                if report.get("mesh") and "missing_knots_nm" not in raw:
                    result = _mesh_compare(result,level(raw["original"]),report["mesh"])
                windows = {k:_window(result,k,v) for k,v in required.items()}
                evidence = []
                for row in rows:
                    if (row["batch"],row["design"],row["scenario"])!=(batch,name,key):
                        continue
                    x,d = row["observed_A"],row["tolerance_A"]
                    evidence.append(dict(record=row,status=_window(result,row["reading"],[x-d,x+d])))
                current = _decision([e["status"] for e in evidence])
                system = _decision(list(windows.values()))
                # Keep repeated electronic results compact. Original optical records stay in report.
                keep = ("status","readings","coarse","bounds","offsets_A","shifts_A","missing_knots_nm","vertex_readings","mesh_change")
                sampled = ({k:_sampled(result,k) for k in result["readings"]}
                           if result["status"]=="within_tolerance" else None)
                scenarios[key] = dict(sampled_A=sampled,windows=windows,current=current,system=system,comparisons=evidence,
                                      readout={k:result[k] for k in keep if k in result},
                                      status=_decision([system,current]))
            status = _decision([design["optical"]]+[v["status"] for v in scenarios.values()])
            designs[name] = dict(optical=design["optical"],scenarios=scenarios,status=status)
        outputs[batch] = dict(designs=designs,accepted=[k for k,v in designs.items() if v["status"]=="pass"])
    return dict(status="computed",results=outputs,batches=batches,required=required,holdouts_csv=holdouts_csv)


def _current_checker(process):
    axes,steps = process["axes"],process["steps"]
    coords = process["coordinates"]
    expected = (2*steps+1)**len(axes)
    points = {tuple(row[a] for a in axes) for row in coords.values()}
    if (len(coords)!=expected or len(points)!=expected or
            any(abs(v)>1 or round(v*steps)/steps!=v for point in points for v in point)):
        raise ValueError("require complete process lattice")

    def check(samples,key,window,model):
        if model is None:
            return dict(status="unresolved",reason="missing_envelope")
        slopes = model["slope_A"]
        error = _real(model["error_A"],False)
        if (not model["source"].strip() or error<0 or set(slopes)!=set(axes)
                or any(_real(x,False)<0 for x in slopes.values())):
            raise ValueError("attribute nonnegative current error and slopes for all axes")
        if any(row["sampled_A"] is None for row in samples.values()):
            return dict(status="unresolved",reason="node_coverage")
        bounds = {label:r["sampled_A"][key] for label,r in samples.items()}
        _,conflicts = _propagate(coords,steps,slopes,{k:a-error for k,(a,b) in bounds.items()},
                                 {k:b+error for k,(a,b) in bounds.items()})
        if conflicts:
            return dict(status="unresolved",reason="inconsistent_envelope",conflicts=conflicts)
        lo,hi = window
        def outside(a,b):
            return (lo is not None and b<lo) or a>hi
        witnesses = [k for k,(a,b) in bounds.items() if outside(a-error,b+error)]
        radius = math.fsum(slopes.values())/(2*steps)
        lower = min(a for a,b in bounds.values())-error-radius
        upper = max(b for a,b in bounds.values())+error+radius
        passed = (lo is None or lower>=lo) and upper<=hi
        return dict(status="fail" if witnesses else "pass" if passed else "unresolved",
                    grid_radius_A=radius,covered_A=[lower,upper],witnesses=witnesses,window_A=window)

    return coords,check


def currents(report,*,envelopes,**request):
    """Require continuous process coverage for current windows and both overload limits."""
    process = report.get("process")
    if not process or set(envelopes)-set(request["batches"]):
        raise ValueError("require arrays from continuous and registered batch envelopes")
    result = replay(report,**request)
    coords,check = _current_checker(process)
    for name,batch in request["batches"].items():
        group = result["results"][name]
        models = envelopes.get(name,{})
        if set(models)-set(group["designs"]):
            raise ValueError("unregistered continuous design")
        limits = {}
        for k in ("positive","negative"):
            values = {c[k]["limit_A"] for c in batch.get("joint",[batch])}
            if len(values)!=1:
                raise ValueError("require common contact limits across joint maps")
            limits[k+"_A"] = [None,values.pop()]
        for design,d in group["designs"].items():
            samples = d["scenarios"]
            if set(samples)!=set(coords):
                raise ValueError("incomplete process readout")
            model = models.get(design,{})
            windows = {k:check(samples,k,v,model.get(k)) for k,v in request["required"].items()}
            contacts = {k:check(samples,k,v,model.get(k)) for k,v in limits.items()}
            states = [d["optical"],process["continuous"][design]["status"]]
            states.extend(row["current"] for row in samples.values())
            states.extend(row["status"] for row in [*windows.values(),*contacts.values()])
            d.update(sampled_status=d["status"],status=_decision(states),continuous=windows,contacts=contacts)
        group["sampled_accepted"] = group["accepted"]
        group["accepted"] = [k for k,v in group["designs"].items() if v["status"]=="pass"]
    return dict(result,process=process,envelopes=envelopes)


if __name__=="__main__":
    if len(sys.argv)==1 or sys.argv[1:]==["continuous"]:
        result = (solve if len(sys.argv)==1 else continuous)(**json.load(sys.stdin))
    else:
        import argparse
        parser = argparse.ArgumentParser()
        parser.add_argument("operation",choices=["estimate","arrays","replay","reference","masks","patch","rings","octants","currents","photocurrent"])
        parser.add_argument("report")
        args = parser.parse_args()
        run = {"estimate":estimate,"arrays":arrays,"replay":replay,"reference":reference,"masks":masks,"patch":patch,"rings":rings,"octants":octants,"currents":currents,"photocurrent":photocurrent}[args.operation]
        with open(args.report,encoding="utf8") as f:
            result = run(json.load(f),**json.load(sys.stdin))
    json.dump(result,sys.stdout,allow_nan=False)
