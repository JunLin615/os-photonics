"""Core Joule loss in a finite guide section, using local material integrals."""
import math
from .open_facet import np, _pair_complex


def _section(layer, scale, k, n, sector, modes, start, reverse, offset):
    from .hybrid_facet import _basis, _rectangle, _inside, _quad
    nx,ny,nz = layer["shape"]
    guide = layer["guide"]
    widths = [*guide["core_nm"],layer["length_nm"]]
    center = guide.get("center_nm",[0,0])
    origin = [c-w/2 for c,w in zip(center,widths)]+[offset]
    pitch = [width/count for width,count in zip(widths,layer["shape"])]
    px,py = layer.get("padding",[0,0])
    origin[0] -= px*pitch[0]
    origin[1] -= py*pitch[1]
    clad = complex(guide["n_clad"],layer.get("k_clad",0))**2
    core = complex(guide["n_core"],layer.get("k_core",0))**2
    if "epsilon_lossless" in guide:
        # The real transverse perturbation leaves Im(epsilon) isotropic.
        core += guide["epsilon_lossless"][2][2]-guide["n_core"]**2
    full = sector == "both"
    directional = isinstance(modes,dict)
    h,u,b,curl = modes["plus"] if directional else modes
    hr,ur,br,_ = modes["minus"] if directional else modes
    a = np.linalg.solve(h,start)
    d = np.linalg.solve(hr,reverse)
    terms = []
    for axis,count in enumerate((nx+2*px,ny+2*py)):
        terms.append([_basis(n,pitch[axis],scale[axis],k,origin[axis]+(i+.5)*pitch[axis],full)[0]
                      for i in range(count)])
    angle = guide.get("angle_rad",0)
    rectangles = {}
    mesh = layer.get("vertices_nm")
    if "_blocks" in layer:
        rectangles = layer["_blocks"]
    elif mesh is not None:
        for iy in range(ny+2*py):
            for ix in range(nx+2*px):
                rectangles[ix,iy] = _quad(n,mesh,ix,iy,scale)
    elif angle:
        c,s = math.cos(angle), math.sin(angle)
        for iy in range(ny+2*py):
            for ix in range(nx+2*px):
                rx = (ix+.5-px-nx/2)*pitch[0]
                ry = (iy+.5-py-ny/2)*pitch[1]
                location = [center[0]+c*rx-s*ry,center[1]+s*rx+c*ry]
                rectangles[ix,iy] = _rectangle(n,pitch[:2],location,scale,angle)
        rx,ry = origin[0]-center[0],origin[1]-center[1]
        origin[:2] = [center[0]+c*rx-s*ry,center[1]+s*rx+c*ry]
    nodes,weights = np.polynomial.legendre.leggauss(layer.get("nodes",6))
    cells = []
    regions = []
    tail = np.zeros((a.shape[1],a.shape[1]),dtype=complex)
    for j in range(nz):
        nodes_here = []
        for t,w in zip(nodes,weights):
            z = (j+.5+.5*t)*pitch[2]
            f = np.exp(1j*k*b*z)[:,None]*a
            g = np.exp(1j*k*br*(widths[2]-z))[:,None]*d
            if directional:
                ux,uy = np.vsplit(u @ f-ur @ g,2)
                ez = curl @ (h @ f+hr @ g)
            else:
                ux,uy = np.vsplit(u @ (f-g),2)
                ez = curl @ (h @ (f+g))
            nodes_here.append((w*k*pitch[2]/2,ux,uy,ez))
        if clad.imag:
            # Whole-plane Hermite products integrate to the identity.
            tail += sum(weight*(clad.imag*(ux.conj().T @ ux + uy.conj().T @ uy)
                        -(1/clad).imag*(ez.conj().T @ ez)) for weight,ux,uy,ez in nodes_here)
        for iy,y in enumerate(terms[1]):
            for ix,x in enumerate(terms[0]):
                inside = _inside(layer,ix,iy)
                regions.append("core" if inside else "clad")
                eps = core if inside else clad
                if "column_index" in layer:
                    index = iy*(nx+2*px)+ix
                    value = complex(*layer["column_index"][index])
                    eps = value**2
                    if "column_epsilon" in layer:
                        tensor = layer["column_epsilon"][index]
                        if tensor is not None:
                            eps += tensor[2][2]-value.real**2
                if rectangles:
                    xx = yy = zz = rectangles[ix,iy]
                elif full:
                    xx = yy = zz = np.kron(x,y)
                else:
                    i = int(sector == "Ex")
                    xx,yy = np.kron(x[i],y[i]),np.kron(x[1-i],y[1-i])
                    zz = np.kron(x[i],y[1-i])
                def integral(material,in_core=False):
                    def longitudinal(ez,ux,uy):
                        if directional and in_core and "column_epsilon" in layer:
                            if tensor is None:
                                return ez
                            return ez+1j*(-tensor[1][2]*ux+tensor[0][2]*uy)
                        if directional and in_core:
                            xz,yz = modes["v"]
                            return ez+1j*(xz*ux+yz*uy)
                        return ez
                    return sum(weight*(material.imag*(ux.conj().T @ xx @ ux + uy.conj().T @ yy @ uy)
                                   -(1/material).imag*(longitudinal(ez,ux,uy).conj().T @ zz @ longitudinal(ez,ux,uy)))
                           for weight,ux,uy,ez in nodes_here)
                gram = integral(eps,inside or "column_epsilon" in layer)
                if clad.imag:
                    tail -= integral(clad) if inside or "column_index" in layer else gram
                cells.append([list(map(_pair_complex,row)) for row in gram])
    return dict(**({"vertices_nm":mesh} if mesh is not None else {}),angle_rad=angle,shape=[nx+2*px,ny+2*py,nz],origin_nm=origin,spacing_nm=pitch,absorption=cells,
                regions=regions,outside=[list(map(_pair_complex,row)) for row in tail],k_clad=layer.get("k_clad",0))


def grid(trial, incident_sqrt_W, *, index, heat_fraction):
    """Return x-fast integrated watts for an aligned local grid in metres."""
    from .hybrid_facet import drive
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (type(heat_fraction) not in (float,int) or not 0 <= heat_fraction <= 1
            or type(index) is not int or not 0 <= index < len(trial.get("volumes",[]))
            or trial["volumes"][index] is None):
        raise ValueError("select a sampled layer and supply heat_fraction in [0,1]")
    reference = drive(trial,incident_sqrt_W)["absorbed_W"][index]
    data = trial["volumes"][index]
    a = np.array([complex(*z) for z in incident_sqrt_W])
    loss = [float(np.vdot(a,np.array([[complex(*v) for v in row] for row in matrix]) @ a).real)
            for matrix in data["absorption"]]
    heat = [heat_fraction*x for x in loss]
    volume = math.prod(v*1e-9 for v in data["spacing_nm"])
    grid = dict(frame="bench",shape=data["shape"],origin_m=[v*1e-9 for v in data["origin_nm"]],
                spacing_m=[v*1e-9 for v in data["spacing_nm"]],
                generation_W_m3=[x/volume for x in heat])
    if data.get("angle_rad"):
        grid.update(frame="rotated_section",angle_rad=data["angle_rad"])
    if "vertices_nm" in data or "faces_nm" in data:
        from .port_receiver import _warp_grid
        _warp_grid(grid,data,heat)
    regions = data.get("regions", ["core"]*len(loss))
    by_region = {r:math.fsum(x for x,t in zip(loss,regions) if t==r) for r in ("core","clad")}
    outside = 0.
    if "outside" in data:
        matrix = np.array([[complex(*v) for v in row] for row in data["outside"]])
        outside = float(np.vdot(a,matrix @ a).real)
    return dict(status="computed",outside_W=outside,regions=regions,region_W=by_region,
                finite_cladding_loss=bool(data.get("k_clad",0)),absorbed_W=loss,heat_W=heat,flux_loss_W=reference,
                quadrature_delta_W=sum(loss)+outside-reference,grid=grid)


def band(*, report, index, heat_fraction, **receiver):
    """Return one sampled layer's heat from a saved hybrid_band report."""
    from .port_receiver import solve
    from .hybrid_facet import drive
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if report["tables"][0].get("model") != "hybrid_band" or report["power_unit"] != "W":
        raise ValueError("require hybrid_band output with volume matrices")
    result = solve(report=report, **receiver)
    samples = {sample["frequency_Hz"]:sample for sample in report["samples"]}
    pieces = []
    for line,request in zip(result["lines"],receiver["lines"]):
        if line["status"] != "computed":
            continue
        trial = dict(samples[line["frequency_Hz"]],status="computed")
        waves = line.get("native_incident",request["incident"])
        line["power"] = drive(trial,waves)
        piece = grid(trial,waves,index=index,heat_fraction=heat_fraction)
        line["deposition"] = piece
        pieces.append(piece)
    total = None
    if pieces:
        layout = pieces[0]["grid"].copy()
        layout.pop("generation_W_m3")
        if any(any(g["grid"][k] != v for k,v in layout.items()) or g["regions"] != pieces[0]["regions"]
               for g in pieces):
            raise ValueError("cannot add mismatched thermal grids")
        heat = [math.fsum(values) for values in zip(*(g["heat_W"] for g in pieces))]
        volume = math.prod(layout["spacing_m"])
        volumes = layout.get("cell_volume_m3",[volume]*len(heat))
        total = dict(regions=pieces[0]["regions"],heat_W=heat,
                     grid=dict(layout,generation_W_m3=[x/v for x,v in zip(heat,volumes)]),
                     outside_W=math.fsum(p["outside_W"] for p in pieces),
                     flux_loss_W=math.fsum(p["flux_loss_W"] for p in pieces),
                     quadrature_delta_W=math.fsum(p["quadrature_delta_W"] for p in pieces))
    return dict(receiver=result,status=result["status"],covered=total,
                grid=total["grid"] if result["status"]=="computed" else None)


def _clip(poly, axis, bound, sign):
    result = []
    for a,b in zip(poly,poly[1:]+poly[:1]):
        da,db = sign*(a[axis]-bound),sign*(b[axis]-bound)
        if da>=0:
            result.append(a)
        if da*db<0:
            result.append(tuple(x+(y-x)*da/(da-db) for x,y in zip(a,b)))
    return result


def _rotated(section,target,z,columns):
    """Clip each transverse footprint against candidate target rectangles."""
    src = section["grid"]
    c,s = math.cos(src.get("angle_rad",0)),math.sin(src.get("angle_rad",0))
    mesh = src.get("vertices_m")
    if mesh is not None:
        mesh = np.asarray(mesh)-target["origin_m"][:2]
    dx,dy,dz = src["spacing_m"]
    hx,hy,hz = target["spacing_m"]
    x0,y0,_ = [a-b for a,b in zip(src["origin_m"],target["origin_m"])]
    nx,ny,nz = src["shape"]
    tx,ty,tz = target["shape"]
    watts = np.asarray(section["heat_W"]).reshape(nz,ny,nx)
    core = (np.asarray(section["regions"])=="core").reshape(nz,ny,nx)
    heat,volume = np.zeros((2,tz,ty,tx))
    complete = True
    if columns is not None:
        depth = z.sum(axis=1)/nz
    for j in range(ny):
        for i in range(nx):
            if columns is not None:
                columns.append([])
            corners = [(x0+x*c-y*s,y0+x*s+y*c) for x,y in
                       ((i*dx,j*dy),((i+1)*dx,j*dy),((i+1)*dx,(j+1)*dy),(i*dx,(j+1)*dy))]
            footprint = dx*dy
            if mesh is not None:
                corners = mesh[[j,j,j+1,j+1],[i,i+1,i+1,i]].tolist()
                footprint = src["cell_volume_m3"][j*nx+i]/dz
            xs,ys = zip(*corners)
            total = 0.
            power = z @ watts[:,j,i]
            material = z @ core[:,j,i]
            for row in range(max(0,math.floor(min(ys)/hy)),min(ty,math.ceil(max(ys)/hy))):
                strip = _clip(_clip(corners,1,row*hy,1),1,(row+1)*hy,-1)
                for col in range(max(0,math.floor(min(xs)/hx)),min(tx,math.ceil(max(xs)/hx))):
                    poly = _clip(_clip(strip,0,col*hx,1),0,(col+1)*hx,-1)
                    if len(poly)<3:
                        continue
                    u,v = poly[0]
                    area = abs(math.fsum((x-u)*(b-v)-(y-v)*(a-u)
                               for (x,y),(a,b) in zip(poly,poly[1:])))/2
                    if columns is not None and area>0:
                        columns[-1].extend([[int((k*ty+row)*tx+col),float(depth[k]*area/footprint)]
                                            for k in np.flatnonzero(depth)])
                    total += area/footprint
                    heat[:,row,col] += power*(area/footprint)
                    volume[:,row,col] += material*(area*dz/(hx*hy*hz))
            if abs(total-1)>1e-10:
                complete = False
    return heat.ravel(),volume.ravel(),complete


def _map(section, target, columns=None):
    source = section["grid"]
    if source["frame"]=="swept_section":
        from .hybrid_sweep import transfer
        return transfer(section,target,columns)
    fractions = []
    complete = True
    rotated = source["frame"] in ("rotated_section","warped_section")
    for i in ([2] if rotated else range(3)):
        width = source["spacing_m"][i]
        a = source["origin_m"][i] + width*np.arange(source["shape"][i]+1)
        b = target["origin_m"][i] + target["spacing_m"][i]*np.arange(target["shape"][i]+1)
        if not (np.all(np.diff(a)>0) and np.all(np.diff(b)>0)):
            raise ValueError("unresolved bench coordinates")
        upper = np.minimum(b[1:,None],a[None,1:])
        lower = np.maximum(b[:-1,None],a[None,:-1])
        matrix = np.maximum(upper-lower,0)/width
        if np.max(abs(matrix.sum(axis=0)-1)) > 1e-10:
            complete = False
        fractions.append(matrix)

    if rotated:
        heat,core,inside = _rotated(section,target,fractions[0],columns)
        return heat,core,inside and complete

    if columns is not None:
        x,y,z = fractions
        depth = z.mean(axis=1)
        tx,ty,_ = target["shape"]
        for row in y.T:
            for col in x.T:
                columns.append([[int((k*ty+j)*tx+i),float(depth[k]*row[j]*col[i])]
                                for k in np.flatnonzero(depth) for j in np.flatnonzero(row)
                                for i in np.flatnonzero(col)])

    def project(values):
        x,y,z = fractions
        cells = np.asarray(values).reshape(source["shape"][::-1])
        return np.einsum("ai,bj,ck,kji->cba",x,y,z,cells,optimize=True).ravel()

    heat = project(section["heat_W"])
    core = project([float(r=="core") for r in section["regions"]])
    return heat, core*(math.prod(source["spacing_m"])/math.prod(target["spacing_m"])), complete


def assemble(*, report, heat_fraction, target, keep_weights=False, clad_weights=False, column_weights=False, include_leads=False, **receiver):
    """Conservatively transfer sampled sections to one bench grid, including S-bends."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (set(target) != {"frame","origin_m","shape","spacing_m"} or target["frame"]!="bench"
            or any(not isinstance(target[name],list) or len(target[name])!=3
                   for name in ("origin_m","shape","spacing_m"))
            or any(type(n) is not int or n<=0 for n in target["shape"])
            or any(type(x) not in (float,int) or not math.isfinite(x)
                   for x in target["spacing_m"]+target["origin_m"])
            or min(target["spacing_m"])<=0):
        raise ValueError("supply bench grid with three positive counts and pitches and finite origin")
    if type(column_weights) is not bool or (column_weights and not keep_weights):
        raise ValueError("column_weights requires keep_weights=True")
    layers = report["tables"][0]["parameters"].get("layers")
    if not layers or any("shape" not in layer for layer in layers):
        raise ValueError("sample every finite layer with shape")
    heat = np.zeros(math.prod(target["shape"]))
    core = np.zeros_like(heat)
    missing = []
    summaries = []
    extra = {}
    inputs = {}
    if type(include_leads) is not bool:
        raise ValueError("include_leads must be boolean")
    if include_leads:
        from .port_receiver import heat as deposit
        leads = report["tables"][0].get("exterior_leads")
        if not leads or any("shape" not in spec for spec in leads.values()):
            raise ValueError("sample all exterior leads")
        data = deposit(report=report,heat_fraction=heat_fraction,**receiver)
        inputs.update(enumerate(data["covered_sections"]))
        inputs.update(data["covered_leads"])
        if not inputs:
            return dict(status="uncovered",grid=None,receiver=data["receiver"])
        extra["leads"] = {}
        if keep_weights:
            extra["reference_leads"] = leads
    else:
        for index in range(len(layers)):
            data = band(report=report,index=index,heat_fraction=heat_fraction,**receiver)
            if data["covered"] is None:
                return dict(status="uncovered",grid=None,receiver=data["receiver"])
            inputs[index] = data["covered"]
    for index,section in inputs.items():
        columns = [] if column_weights else None
        mapped, fraction, complete = _map(section,target,columns)
        if not complete:
            missing.append(index)
        heat += mapped
        core += fraction
        summary = dict(index=index,heat_W=math.fsum(section["heat_W"]),
                              mapped_W=math.fsum(mapped),outside_W=section["outside_W"],
                              flux_loss_W=section["flux_loss_W"],quadrature_delta_W=section["quadrature_delta_W"])
        if "vertices_m" in section["grid"] or "faces_m" in section["grid"]:
            summary["region_heat_W"] = {
                name:math.fsum(q for q,r in zip(section["heat_W"],section["regions"]) if r==name)
                for name in ("core","clad")}
            summary["unmapped_heat_W"] = summary["heat_W"]-summary["mapped_W"]
        if isinstance(index,int):
            summaries.append(summary)
        else:
            extra["leads"][index] = summary
        if keep_weights and complete:
            if columns is not None:
                for column in columns:
                    norm = math.fsum(w for _,w in column)
                    if abs(norm-1)>1e-9:
                        raise ValueError("incomplete column coverage")
                    for entry in column:
                        entry[1] /= norm
                summary["column_volume_m3"] = [math.prod(section["grid"]["spacing_m"])
                                               *section["grid"]["shape"][2]]*len(columns)
                if "cell_volume_m3" in section["grid"]:
                    dv = np.asarray(section["grid"]["cell_volume_m3"]).reshape(-1,len(columns))
                    summary["column_volume_m3"] = dv.sum(axis=0).tolist()
                summary.update(column_weights=columns,column_regions=section["regions"][:len(columns)])
            weights = fraction / math.fsum(fraction)
            summary["core_weights"] = [[int(i),float(weights[i])] for i in np.flatnonzero(weights)]
            if clad_weights and "clad" in section["regions"]:
                complement = dict(section,regions=["core" if r=="clad" else "clad" for r in section["regions"]])
                _,clad,_ = _map(complement,target)
                weights = clad / math.fsum(clad)
                summary["clad_weights"] = [[int(i),float(weights[i])] for i in np.flatnonzero(weights)]
    status = "partial" if missing or data["status"]!="computed" else "mapped"
    volume = math.prod(target["spacing_m"])
    return dict(status=status,sections=summaries,uncovered_sections=missing,**extra,
                **(dict(reference_layers=layers) if keep_weights else {}),
                uncovered_incident_W=data["receiver"]["uncovered_incident_power"],
                covered_heat_W=heat.tolist(),core_fraction=core.tolist(),
                grid=dict(target,generation_W_m3=(heat/volume).tolist()) if status=="mapped" else None)


def _update_index(layer,key,loss,law,weights,temperature_K,t):
    core = layer["guide"][key]
    if isinstance(core,dict):
        if core.get("model")!="temperature" or law!={"reference_K":core["temperature_K"]}:
            raise ValueError("thermal table requires its original reference_K only")
        planes = core["thermal_index"]["planes"]
        lo,hi = planes[0]["temperature_K"],planes[-1]["temperature_K"]
        if any(not lo<=temperature_K[i]<=hi for i,_ in weights):
            raise ValueError("temperature outside material domain")
        layer["guide"] = dict(layer["guide"],**{key:dict(core,temperature_K=t)})
        return
    if (not isinstance(law,dict) or set(law)!={"reference_K","valid_K","dn_dK","dk_dK"}
            or not isinstance(law["valid_K"],list) or len(law["valid_K"])!=2
            or any(type(v) not in (int,float) or not math.isfinite(v)
                   for v in [*law["valid_K"],law["reference_K"],law["dn_dK"],law["dk_dK"]])):
        raise ValueError("require bounded real index and extinction slopes")
    lo,hi = law["valid_K"]
    if not 0<lo<=law["reference_K"]<=hi or any(not lo<=temperature_K[i]<=hi for i,_ in weights):
        raise ValueError("temperature outside material domain")
    delta = t-law["reference_K"]
    layer["guide"] = dict(layer["guide"],**{key:core+delta*law["dn_dK"]})
    layer[loss] = layer.get(loss,0)+delta*law["dk_dK"]


def return_band(*, cold, mapping, temperature_K, materials, expansion_per_K=None, mechanics=None, transverse=False, lead_materials=None, lead_transverse=False, finite_clad=None, lead_expansion_per_K=None, lead_mechanics=None, current=None):
    """Compute a fresh band from temperatures on the original geometry."""
    return _return(cold,mapping,temperature_K,materials,expansion_per_K,cold if current is None else current,mechanics,transverse,lead_materials,lead_transverse,finite_clad,lead_expansion_per_K,lead_mechanics)


def _columns(layer,section,law,temperature_K,host=None):
    weights = section.get("column_weights")
    if not weights:
        raise ValueError("assemble with column_weights=True for transverse feedback")
    temperatures,indices = [],[]
    for region,column in zip(section["column_regions"],weights):
        local = dict(layer)
        if host is not None and region=="clad":
            local.update(guide=dict(local["guide"],n_clad=host[0]),k_clad=host[1])
        key,loss = "n_"+region,"k_"+region
        rule = law.get("clad") if region=="clad" else {k:v for k,v in law.items() if k!="clad"}
        t = math.fsum(temperature_K[i]*w for i,w in column)
        if rule is not None:
            _update_index(local,key,loss,rule,column,temperature_K,t)
        index = local["guide"][key]
        indices.append(index if isinstance(index,dict) else [index,local.get(loss,0)])
        temperatures.append(t)
    layer["column_index"] = indices
    return temperatures


def _return(cold,mapping,temperature_K,materials,expansion_per_K,current,mechanics=None,transverse=False,lead_materials=None, lead_transverse=False, finite_clad=None, lead_expansion_per_K=None, lead_mechanics=None):
    """Re-evaluate internal cores at volume-mean temperatures, optionally including leads."""
    from .hybrid_band import solve
    from copy import deepcopy
    table = cold["tables"][0]
    params = deepcopy(table["parameters"])
    layers = params["layers"]
    if current.get("closed_layers"):
        # Recover cold ordering only for the material update. Closed gaps have
        # zero volume. Use the fixed transparent index even on reopening.
        sections = iter(mapping["sections"])
        indices = current["tables"][0]["cold_layer_indices"]
        if len(indices)!=len(mapping["sections"]) or indices!=[
                i for i in range(len(layers)) if i not in current["closed_layers"]]:
            raise ValueError("inconsistent compact section indices")
        mapping = dict(mapping,sections=[dict(index=i,closed=True) if i not in indices
                                        else dict(next(sections),index=i) for i in range(len(layers))])
    if (mapping.get("reference_layers")!=current["tables"][0]["parameters"]["layers"] or mapping["status"]!="mapped" or len(mapping["sections"])!=len(layers)
            or not isinstance(temperature_K,list) or len(temperature_K)!=math.prod(mapping["grid"]["shape"])
            or any(type(v) not in (int,float) or not math.isfinite(v) or v<=0 for v in temperature_K)
            or not isinstance(materials,list) or len(materials)!=len(layers)):
        raise ValueError("require complete thermal mapping, positive grid temperatures and one law per layer")
    if finite_clad is not None and len(finite_clad)!=len(layers):
        raise ValueError("one finite host per section")
    if type(transverse) is not bool or (transverse and params["polarization"]!="both"):
        raise ValueError("transverse feedback requires both sectors")
    swept = mechanics is not None and mechanics.get("relief_sweep",False)
    columns = []
    clad_means = [None]*len(layers)
    means = []
    for layer,section,law in zip(layers,mapping["sections"],materials):
        finite = None
        if finite_clad is not None:
            from .hybrid_solid import finite_columns
            finite = finite_clad[section["index"]]
            actual = layer.pop("column_index",None)
            if not transverse or actual!=finite_columns(layer,finite):
                raise ValueError("cold columns must match the prescribed finite cladding")
        if "column_index" in layer:
            raise ValueError("thermal feedback requires cold core and clad indices without column_index")
        if section.get("closed"):
            if "continuous_orders" not in layer or law.get("dn_dK")!=0 or law.get("dk_dK")!=0:
                raise ValueError("closable gaps require fixed transparent indices")
            means.append(None)  # inactive slot, no hot volume
            continue
        if not section.get("core_weights"):
            raise ValueError("assemble with keep_weights=True")
        t = math.fsum(temperature_K[i]*w for i,w in section["core_weights"])
        means.append(t)
        law = dict(law)
        if "continuous_orders" in layer:
            if "clad" in law or mechanics is not None or law.get("dk_dK",0):
                raise ValueError("a continuous gap requires a single transparent law and planar sections")
            _update_index(layer,"n_core","k_core",law,section["core_weights"],temperature_K,t)
            layer.pop("k_core",None)
            layer["guide"]["n_clad"] = layer["guide"]["n_core"]
            if transverse:
                columns.append([t])
            continue
        if transverse:
            columns.append(_columns(layer,section,law,temperature_K,finite))
        if "clad" in law:
            weights = section.get("clad_weights")
            if not weights:
                raise ValueError("cladding feedback needs padding and keep_weights=True, clad_weights=True")
            tc = math.fsum(temperature_K[i]*w for i,w in weights)
            clad_means[section["index"]] = tc
            # In swept sections update only finite host columns. Leave
            # the infinite exterior and vacated core cells at the cold index.
            host = law.pop("clad")
            if finite is None and not (swept and transverse):
                _update_index(layer,"n_clad","k_clad",host,weights,temperature_K,tc)
        _update_index(layer,"n_core","k_core",law,section["core_weights"],temperature_K,t)
    if expansion_per_K is not None:
        if (not isinstance(expansion_per_K,list) or len(expansion_per_K)!=len(layers)
                or any(not isinstance(row,list) or len(row)!=3 or
                       any(type(v) not in (float,int) or not math.isfinite(v) for v in row)
                       for row in expansion_per_K)):
            raise ValueError("supply [width,height,length] expansion coefficients per internal section")
        for layer,coeff,law,t in zip(layers,expansion_per_K,materials,means):
            if "vertices_nm" in layer or "faces_nm" in layer:
                raise ValueError("use fitted mechanics to move explicit column vertices")
            x,y,z = [1+alpha*(t-law["reference_K"]) for alpha in coeff]
            width,height = layer["guide"]["core_nm"]
            layer["guide"] = dict(layer["guide"],core_nm=[width*x,height*y])
            layer["length_nm"] *= z
    from fractions import Fraction
    from .touchstone import _decimal
    request = dict(source=table["source"]+" (thermal return)",parameters=params,min_overlap=cold["min_overlap"],
                frequencies_Hz=[_decimal(r["frequency_Hz"]) for r in cold["samples"]],
                reference_ohm=float(Fraction(table["reference_ohm"])),
                save_traces=table.get("save_traces",False),windows=table.get("windows",()),
                subspaces=table.get("subspaces"),assignment_gap=table.get("assignment_gap"),retain=table.get("retain"),
                project_waves=table.get("project_waves"),exterior_planes_nm=table.get("exterior_planes_nm"),
                exterior_leads=table.get("exterior_leads"))
    lead_K = {}
    lead_columns = {}
    if type(lead_transverse) is not bool or (lead_transverse and
            (not lead_materials or params["polarization"]!="both")):
        raise ValueError("lead_transverse requires lead_materials and both sectors")
    if lead_materials is not None or "leads" in mapping:
        leads = {key:deepcopy(v) for key,v in (table.get("exterior_leads") or {}).items()}
        if (not leads or not isinstance(lead_materials,dict) or set(leads)!=set(lead_materials)
                or set(mapping.get("leads",{}))!=set(leads)
                or mapping.get("reference_leads")!=current["tables"][0].get("exterior_leads")):
            raise ValueError("require complete lead mapping and one law per side")
        for side,spec in leads.items():
            if "column_index" in spec:
                raise ValueError("lead feedback requires cold indices without column_index")
            spec.setdefault("guide",params[side])
            law = dict(lead_materials[side])
            if lead_transverse:
                lead_columns[side] = _columns(spec,mapping["leads"][side],law,temperature_K)
            lead_K[side] = {}
            for region in (["clad","core"] if "clad" in law else ["core"]):
                weights = mapping["leads"][side].get(region+"_weights")
                if not weights:
                    raise ValueError("lead feedback needs sampled region weights")
                t = math.fsum(temperature_K[i]*w for i,w in weights)
                rule = law.pop("clad") if region=="clad" else law
                _update_index(spec,"n_"+region,"k_"+region,rule,weights,temperature_K,t)
                lead_K[side][region] = t
        request["exterior_leads"] = leads
    lead_strains = {}
    if lead_expansion_per_K is not None:
        if (mechanics is not None or not lead_K or not isinstance(lead_expansion_per_K,dict)
                or set(lead_expansion_per_K)!=set(lead_K)):
            raise ValueError("free lead expansion requires a coefficient triple per mapped lead without solid constraints")
        planes = list(table["exterior_planes_nm"])
        cold_end = sum(t["length_nm"] for t in table["parameters"]["layers"])
        hot_end = sum(t["length_nm"] for t in layers)
        for side,coeff in lead_expansion_per_K.items():
            if (not isinstance(coeff,list) or len(coeff)!=3 or
                    any(type(x) not in (float,int) or not math.isfinite(x) for x in coeff)):
                raise ValueError("supply finite width, height and axial expansion coefficients")
            delta = lead_K[side]["core"]-lead_materials[side]["reference_K"]
            strain = [delta*x for x in coeff]
            if any(not math.isfinite(x) or x<=-1 for x in strain):
                raise ValueError("invalid lead stretch")
            lead_strains[side] = strain
            guide = leads[side]["guide"]
            guide["core_nm"] = [w*(1+e) for w,e in zip(guide["core_nm"],strain)]
            if side=="left":
                planes[0] *= 1+strain[2]
            else:
                planes[1] = hot_end+(planes[1]-cold_end)*(1+strain[2])
        request["exterior_planes_nm"] = planes
    if lead_mechanics is not None:
        if any(x is not None for x in (mechanics,expansion_per_K,lead_expansion_per_K)) or not lead_K:
            raise ValueError("use mapped leads and a single mechanical model without free expansion")
        if isinstance(lead_mechanics,dict) and set(lead_mechanics)=={"shared"}:
            from .hybrid_shared import constrained
            lead_mechanics = lead_mechanics["shared"]
        else:
            from .hybrid_leads import constrained
        outcome = constrained(request,cold,mapping["grid"],temperature_K,lead_mechanics)
    elif mechanics is None:
        outcome = dict(report=solve(**request))
    else:
        from .hybrid_solid import thermal_return
        if expansion_per_K is not None:
            raise ValueError("choose either constrained mechanics or free expansion")
        outcome = thermal_return(band=request,grid=mapping["grid"],temperature_K=temperature_K,**mechanics)
    if lead_strains:
        outcome.update(lead_strain=lead_strains,lead_expansion_per_K=lead_expansion_per_K)
    if lead_columns:
        outcome["lead_column_K"] = lead_columns
    if lead_K:
        outcome.update(lead_K=lead_K,lead_materials=lead_materials)
    if transverse:
        outcome["column_K"] = columns
    if any(t is not None for t in clad_means):
        outcome["clad_mean_K"] = clad_means
    return dict(status=outcome["report"]["status"],mean_K=means,materials=materials,
                expansion_per_K=expansion_per_K,**outcome)


def _joint_mapping(mapping,profile,count,transverse=False):
    """Return each original material's volume mean across all shared slabs."""
    weights = np.zeros((count,len(mapping["core_fraction"])))
    slabs = mapping["sections"]
    for slab,layer,owners in zip(slabs,mapping["reference_layers"],profile["column_sections"]):
        volumes = slab.get("column_volume_m3",[layer["length_nm"]]*len(owners))
        for owner,column,volume in zip(owners,slab["column_weights"],volumes):
            if owner>=0:
                for i,w in column:
                    weights[owner,i] += volume*w
    sections = []
    for j,row in enumerate(weights):
        norm = math.fsum(row)
        if not norm:
            raise ValueError("missing material after joint partition")
        sections.append(dict(index=j,core_weights=[[int(i),float(row[i]/norm)]
                                                    for i in np.flatnonzero(row)]))
    if transverse:
        width = len(profile["column_sections"][0])
        by_column = [[{} for _ in range(width)] for _ in sections]
        regions = [[None]*width for _ in sections]
        for slab,cores,hosts in zip(slabs,profile["column_sections"],profile["clad_sections"]):
            for j,(core,host) in enumerate(zip(cores,hosts)):
                owner = max(core,host)
                if owner<0:
                    continue
                regions[owner][j] = "core" if core>=0 else "clad"
                row = by_column[owner][j]
                for k,w in slab["column_weights"][j]:
                    row[k] = row.get(k,0.)+slab["column_volume_m3"][j]*w

        def normalized(row):
            norm = math.fsum(row.values())
            if not norm:
                raise ValueError("missing column after joint partition")
            return [[i,w/norm] for i,w in row.items()]

        for section,columns,labels in zip(sections,by_column,regions):
            section.update(column_weights=[normalized(row) for row in columns],column_regions=labels)
            host = {}
            for row,label in zip(columns,labels):
                if label=="clad":
                    for i,w in row.items():
                        host[i] = host.get(i,0.)+w
            if host:
                section["clad_weights"] = normalized(host)
    mapping.update(slabs=slabs,sections=sections)


def _relief_mapping(mapping):
    """Recombine moving slabs into a single thermal material by occupied volume."""
    # Exclude feed volumes from the device mean. Each slab has uniform
    # transverse pitch, so its core volume is occupied count times length.
    weights = np.zeros(len(mapping["core_fraction"]))
    for slab,layer in zip(mapping["sections"],mapping["reference_layers"]):
        nx,ny,_ = layer["shape"]
        count = sum(map(sum,layer["core_mask"])) if "core_mask" in layer else nx*ny
        for i,w in slab["core_weights"]:
            weights[i] += count*layer["length_nm"]*w
    total = math.fsum(weights)
    summary = dict(index=0,core_weights=[[int(i),float(weights[i]/total)] for i in np.flatnonzero(weights)])
    slabs = mapping["sections"]
    for field in ("heat_W","mapped_W","outside_W","flux_loss_W","quadrature_delta_W"):
        summary[field] = math.fsum(s[field] for s in slabs)
    mapping.update(slabs=slabs,sections=[summary])


def _column_contact(layers,profile,i,patch):
    """Projected quadrilateral at the snapped height of one material column."""
    layer = layers[0]
    nx,ny,_ = layer["shape"]
    j,k = patch["column_ji"]
    if (type(j)!=int or type(k)!=int or not 0<=j<ny or not 0<=k<nx or "xy_m" in patch
            or "polygon_m" in patch):
        raise ValueError("give one guide column instead of bench coordinates")
    corners = [(j,k),(j,k+1),(j+1,k+1),(j+1,k)]
    if profile is None:
        guide = layer["guide"]
        x,y = guide.get("center_nm",[0,0])
        dx,dy = guide["core_nm"]
        angle = guide.get("angle_rad",0.)
        c,s = math.cos(angle),math.sin(angle)
        points = [[x+c*u-s*v,y+s*u+c*v] for a,b in corners
                  for u,v in [((b/nx-.5)*dx,(a/ny-.5)*dy)]]
        height = math.fsum(l["length_nm"] for l in layers[:i])
    else:
        if "swept_faces_nm" not in profile:
            raise ValueError("column contacts need swept relief")
        heights = [profile["entrance_nm"],*profile["joints_nm"],profile["exit_nm"]]
        height = heights[i][j][k]
        plane = profile["planes_nm"].index(height)
        mesh = profile["swept_faces_nm"][plane-1][-1] if plane else profile["swept_faces_nm"][0][0]
        px,py = layer.get("padding",[0,0])
        points = [mesh[a+py][b+px] for a,b in corners]
    return height*1e-9,dict(patch,polygon_m=[[1e-9*x,1e-9*y] for x,y in points])


def _overlap(left,right):
    # Each convex polygon is counterclockwise. A shared edge alone has zero area.
    for p,q in ((left,right),(right,left)):
        for (x,y),(a,b) in zip(p,p[1:]+p[:1]):
            if all((a-x)*(v-y)<=(b-y)*(u-x) for u,v in q):
                return False
    return True


def _loaded_contact(patch,location):
    """Axial fixture law on the physical junction before thermal snapping."""
    law = patch["pressure_law"]
    keys = {"source","reference_z_m","preload_Pa","slope_Pa_m","table","tolerance_Pa"}
    def finite(v):
        return type(v) in (int,float) and math.isfinite(v)
    if (set(law)-{"unilateral"}!=keys or "resistance_m2K_W" in patch or not isinstance(law["source"],str)
            or not law["source"].strip() or not all(finite(law[k]) for k in keys-{"source","table"})
            or law["preload_Pa"]<0 or law["tolerance_Pa"]<0):
        raise ValueError("give one sourced pressure law instead of fixed resistance")
    table = law["table"]
    if (len(table)<2 or any(len(row)!=2 or not all(finite(v) and v>=0 for v in row) for row in table)
            or any(a[0]>=b[0] for a,b in zip(table,table[1:]))):
        raise ValueError("give ordered pressure and nonnegative area resistance pairs")
    pressure = law["preload_Pa"]+law["slope_Pa_m"]*(location-law["reference_z_m"])
    if "unilateral" in law:
        spring = law["unilateral"]
        if (set(spring)!={"support_N_m","gap_k_W_mK","tolerance_m"}
                or not all(finite(v) and v>0 for v in spring.values())
                or not law["slope_Pa_m"] or table[0][0]!=0):
            raise ValueError("give positive support stiffness, gap conductivity and tolerance, nonzero slope and zero pressure row")
        if "polygon_m" in patch:
            (a,b),(c,d),(e,f),(g,h) = patch["polygon_m"]
            area = ((e-a)*(h-d)-(f-b)*(g-c))/2
        else:
            a,b,c,d = patch["xy_m"]
            area = (c-a)*(d-b)
        if not finite(area) or area<=0:
            raise ValueError("require positive projected spring area")
        # Compression is split between the distributed contact and a
        # compliant support in series. The fixture cannot pull the guide.
        stiffness = abs(law["slope_Pa_m"])
        gap = max(0.,-pressure/stiffness)
        pressure = max(0.,pressure)/(1+stiffness*area/spring["support_N_m"])
        force = -math.copysign(pressure*area,law["slope_Pa_m"])
        patch = dict(patch,gap_m=gap,separated=gap>0,reaction_z_N=force,
                     support_travel_m=abs(force)/spring["support_N_m"],projected_area_m2=area)
        if gap:
            return dict(patch,pressure_Pa=0.,
                        resistance_m2K_W=table[0][1]+gap/spring["gap_k_W_mK"])
    for (a,x),(b,y) in zip(table,table[1:]):
        if a<=pressure<=b:
            f = (pressure-a)/(b-a)
            return dict(patch,pressure_Pa=pressure,resistance_m2K_W=x*(1-f)+y*f)
    raise ValueError("pressure outside contact calibration")


def register_contacts(grid,report,patches):
    """Resolve moving junctions onto links between thermal cell centers."""
    dz,z = grid["spacing_m"][2],grid["origin_m"][2]
    layers = report["tables"][0]["parameters"]["layers"]
    result = []
    for patch in patches:
        if "boundary" not in patch:
            if "column_ji" in patch or "pressure_law" in patch:
                raise ValueError("column and loaded contacts require a boundary")
            result.append(patch)
            continue
        i = patch["boundary"]
        limit = patch["max_shift_m"]
        profile = report.get("relief")
        count = len(profile.get("joints_nm",[]))+1 if profile else len(layers)
        if (type(i)!=int or not 0<=i<=count or "z_m" in patch or profile and "column_ji" not in patch
                or type(limit) not in (int,float) or not 0<=limit<float("inf")):
            raise ValueError("require a registered section boundary and nonnegative registration limit")
        if "column_ji" in patch:
            location,patch = _column_contact(layers,profile,i,patch)
        else:
            location = 1e-9*math.fsum(layer["length_nm"] for layer in layers[:i])
        location += 1e-9*report["tables"][0].get("bench_origin_nm",0.)
        if "pressure_law" in patch:
            patch = _loaded_contact(patch,location)
        face = math.floor((location-z)/dz+.5)
        position = z+face*dz
        if not 0<face<grid["shape"][2] or abs(location-position)>limit+1e-10*dz:
            raise ValueError("moving junction exceeds internal contact registration limit")
        result.append(dict(patch,z_m=position,physical_z_m=location,
                           shift_m=position-location,face=face))
    return result


def axial_contacts(grid,conductivity,patches,*,background=()):
    """Reduce convex bench contact patches to parallel through-face links."""
    nx,ny,nz = grid["shape"]
    dx,dy,dz = grid["spacing_m"]
    x,y,z = grid["origin_m"]
    areas = {}
    prior = []
    for patch in patches:
        if "polygon_m" in patch:
            poly = patch["polygon_m"]
            if (len(poly)!=4 or "xy_m" in patch or
                    not all(type(v) in (int,float) and math.isfinite(v) for pt in poly for v in pt)
                    or not all((u-r)*(t-w)>(v-w)*(s-r)
                        for (r,w),(u,v),(s,t) in zip(poly,poly[1:]+poly[:1],poly[2:]+poly[:2]))):
                raise ValueError("require convex counterclockwise contact")
            xs,ys = zip(*poly)
            a,b,c,d = min(xs),min(ys),max(xs),max(ys)
        else:
            a,b,c,d = patch["xy_m"]
            poly = [(a,b),(c,b),(c,d),(a,d)]
        h = patch["z_m"]
        resistance = patch["resistance_m2K_W"]
        if (not all(type(v) in (int,float) and math.isfinite(v) for v in (a,b,c,d,h,resistance))
                or not a<c or not b<d or resistance<0):
            raise ValueError("give a finite xy rectangle, plane and nonnegative contact resistance")
        plane = round((h-z)/dz)
        # Only absorb coordinate roundoff at a represented face.
        if (not 0<plane<nz or abs(h-z-plane*dz)>1e-10*dz or
                a<x-1e-10*dx or b<y-1e-10*dy or c>x+(nx+1e-10)*dx or d>y+(ny+1e-10)*dy):
            raise ValueError("contact must fit on an internal axial grid face")
        for p,previous in prior:
            if p==plane and _overlap(poly,previous):
                raise ValueError("overlapping contact patches")
        prior.append((plane,poly))
        for j in range(ny):
            height = max(0.,min(d,y+(j+1)*dy)-max(b,y+j*dy))
            if not height:
                continue
            for i in range(nx):
                width = max(0.,min(c,x+(i+1)*dx)-max(a,x+i*dx))
                if width:
                    if "polygon_m" in patch:
                        piece = _clip(_clip(poly,0,x+i*dx,1),0,x+(i+1)*dx,-1)
                        piece = _clip(_clip(piece,1,y+j*dy,1),1,y+(j+1)*dy,-1)
                        if len(piece)<3:
                            continue
                        u,v = piece[0]
                        area = abs(math.fsum((r-u)*(t-v)-(s-u)*(w-v)
                                   for (r,w),(s,t) in zip(piece,piece[1:])))/2
                        if not area:
                            continue
                    else:
                        area = width*height
                    node = ((plane-1)*ny+j)*nx+i
                    areas.setdefault(node,[]).append((area/(dx*dy),resistance))
    open_r = {a:r for a,b,r in background}
    contacts = []
    for node in open_r:
        areas.setdefault(node,[])
    for node,pieces in sorted(areas.items()):
        neighbor = node+nx*ny
        bulk = dz/2*(1/conductivity[node]+1/conductivity[neighbor])
        bare = max(0.,1-math.fsum(f for f,_ in pieces))
        parallel = bare/(bulk+open_r.get(node,0.))+math.fsum(f/(bulk+r) for f,r in pieces)
        contacts.append([node,neighbor,max(0.,1/parallel-bulk)])
    return contacts


def conductivities(mapping,profile,background,pairs,lead_pairs=None):
    """Volume-average scalar conductivities over occupied and exposed bench cells."""
    from .open_facet import _positive
    leads = mapping.get("leads",{})
    if set(leads)!=set(lead_pairs or {}):
        raise ValueError("give one conductivity pair per mapped lead")
    names = sorted(leads)
    sections = len(pairs)
    materials = list(pairs)+[lead_pairs[k] for k in names]
    if (not _positive(background) or not pairs
            or any(len(row)!=2 or not all(map(_positive,row)) for row in materials)):
        raise ValueError("supply positive background and [core,clad] conductivities")
    grid = mapping["grid"]
    size = math.prod(grid["shape"])
    volume = math.prod(grid["spacing_m"])
    weights = np.zeros((len(materials),2,size))
    for i,slab in enumerate(mapping["sections"]+[leads[k] for k in names]):
        for j,(column,v,label) in enumerate(zip(slab["column_weights"],slab["column_volume_m3"],
                                                slab["column_regions"])):
            region = int(label=="clad")
            owner = i if profile is None or i>=len(mapping["sections"]) else profile["clad_sections" if region else "column_sections"][i][j]
            if owner<0:
                continue
            for cell,w in column:
                weights[owner,region,cell] += v*w/volume
    remainder = 1-weights.sum(axis=(0,1))
    if remainder.min() < -1e-9:
        raise ValueError("overlapping materials on the thermal grid")
    # If coverage closes above one by roundoff, renormalize the occupied
    # fractions together instead of adding negative background conductivity.
    weights /= np.maximum(1.,1-remainder)
    remainder = np.maximum(0.,remainder)
    conductivity = background*remainder+np.einsum("ij,ijk->k",materials,weights)
    extra = {}
    if names:
        extra = dict(lead_fractions={k:weights[sections+i].tolist() for i,k in enumerate(names)},
                     lead_k_W_mK=lead_pairs)
    return dict(k_W_mK=conductivity.tolist(),background_fraction=remainder.tolist(),
                section_fractions=weights[:sections].tolist(),**extra,section_k_W_mK=pairs,background_k_W_mK=background)


def steady(*, cold, target, materials, thermal, heat_fraction, tolerance_K, max_steps,
           expansion_per_K=None, follow_exit=False, mechanics=None, save_previous_grid=False, transverse=False,
           follow_solid_m=None, surface_patches=None, lead_materials=None, lead_transverse=False,
           lead_expansion_per_K=None, lead_mechanics=None, finite_clad=None, section_k_W_mK=None, lead_k_W_mK=None, contact_patches=None, modal_return=None, _initial=None, **receiver):
    """Fixed-point iteration on internal core means with a prescribed thermal grid."""
    from .open_facet import _positive
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    from os_physics import solve
    if (not _positive(tolerance_K) or type(max_steps) is not int or max_steps<1
            or not isinstance(thermal,dict) or set(thermal)&(set(target)|{"generation_W_m3"})):
        raise ValueError("specify a positive tolerance, step count and independent thermal properties")
    if type(save_previous_grid) is not bool:
        raise ValueError("save_previous_grid must be boolean")
    if type(follow_exit) is not bool:
        raise ValueError("follow_exit must be boolean")
    if follow_solid_m is not None:
        from .hybrid_solid import thermal_box
        if mechanics is None or not _positive(follow_solid_m):
            raise ValueError("follow_solid_m requires mechanics and a positive motion tolerance")
        reference = mechanics["solid"]["nodes_m"]
        mechanics = dict(mechanics,sample_nodes_m=reference)
        initial_target = target
    if surface_patches is not None and follow_solid_m is None:
        raise ValueError("surface_patches require follow_solid_m")
    temperatures = [m["reference_K"] for m in materials]
    clad = [m["clad"]["reference_K"] if "clad" in m else None for m in materials]
    use_clad = any(t is not None for t in clad)
    moving_faces = mechanics is not None and mechanics.get("relief_snap_nm") is not None
    if moving_faces and (transverse or use_clad) and not (transverse and mechanics.get("relief_sweep")):
        raise ValueError("moving column feedback requires transverse and relief_sweep")
    joint = moving_faces and len(materials)>1
    partitioned = joint or (moving_faces and mechanics.get("relief_sweep",False))
    lead_K = {}
    if lead_materials is not None:
        if not isinstance(lead_materials,dict) or not lead_materials:
            raise ValueError("supply lead laws keyed by side")
        for side,law in lead_materials.items():
            lead_K[side] = dict(core=law["reference_K"])
            if "clad" in law:
                lead_K[side]["clad"] = law["clad"]["reference_K"]
    if section_k_W_mK is not None:
        if (not transverse or len(section_k_W_mK)!=len(materials) or "k_W_mK" not in thermal
                or set(lead_K)!=set(lead_k_W_mK or {})):
            raise ValueError("use transverse, background k_W_mK and conductivity pairs per section and lead")
    elif lead_k_W_mK is not None or contact_patches is not None:
        raise ValueError("lead conductivity and contact patches require section_k_W_mK")
    if contact_patches is not None and "contacts" in thermal:
        raise ValueError("choose contact_patches or explicit grid contacts")
    reactions = any("reaction_triangles" in p for p in contact_patches or [])
    if reactions and mechanics is None:
        raise ValueError("reaction_triangles require mechanics")
    if lead_mechanics is not None and modal_return is not None:
        raise ValueError("moving port bases need separately registered external loads")
    stops = (lead_mechanics or {}).get("shared",{}).get("stops")
    if stops is not None:
        from .hybrid_contact import links
        if transverse or section_k_W_mK is not None or "contacts" in thermal:
            raise ValueError("shared stops use fixed thermal properties and layer means")
        links(target,stops,[])
        for s in stops:
            if s["layer"]>=len(materials) or any(materials[s["layer"]].get(k)!=0 for k in ("dn_dK","dk_dK")):
                raise ValueError("closable gaps require fixed transparent indices")
    report = cold if _initial is None else _initial
    history = []
    previous_grid = previous_columns = previous_lead_columns = None
    check_grid = mechanics is not None or lead_mechanics is not None or transverse or lead_transverse
    def close(model, state):
        from .port_load import thermal as load_at
        if isinstance(modal_return, dict) and "knots" in modal_return:
            i = modal_return.get("section")
            if (type(i) is not int or not 0 <= i < len(state)
                    or set(modal_return) != {"knots","section","load_source","max_condition"}):
                raise ValueError("supply a thermal load and a valid section")
            load = load_at(knots=modal_return["knots"], temperature_K=state[i],
                           channels=receiver["channels"], reference_planes_nm=receiver["reference_planes_nm"])
            from .port_receiver import feedback
            result = feedback(report=model, load=load, load_source=modal_return["load_source"],
                              max_condition=modal_return["max_condition"], **receiver)
            return dict(result, thermal_load=load)
        from .port_receiver import feedback
        if not isinstance(modal_return,dict) or set(modal_return)-{"load","load_source","load_gauges","max_condition"}:
            raise ValueError("supply passive modal return settings")
        return feedback(report=model,**modal_return,**receiver)

    for step in range(max_steps):
        drive = receiver
        if modal_return is not None:
            loop = close(report, temperatures)
            if loop["status"]!="computed":
                return dict(status="incomplete",history=history,report=report,modal_return=loop)
            drive = dict(receiver,lines=loop["loaded_lines"])
        mapping = assemble(report=report,target=target,heat_fraction=heat_fraction,
                           keep_weights=True,clad_weights=use_clad or bool(lead_K),
                           column_weights=transverse or lead_transverse or partitioned,
                           include_leads=bool(lead_K),**drive)
        if mapping["status"]!="mapped":
            return dict(status="incomplete",history=history,mapping=mapping,report=report)
        properties = thermal
        if stops is not None:
            if stops[0].get("nodal"):
                from .hybrid_local import thermal_links
                contacts = thermal_links(target,thermal["k_W_mK"],stops,report)
            else:
                contacts = links(target,stops,report.get("closed_layers",[]))
            properties = dict(thermal,contacts=contacts)
            mapping["contacts"] = properties["contacts"]
        if section_k_W_mK is not None:
            mix = conductivities(mapping,report.get("relief"),thermal["k_W_mK"],section_k_W_mK,lead_k_W_mK)
            mapping["thermal_mix"] = mix
            properties = dict(thermal,k_W_mK=mix["k_W_mK"])
            if contact_patches is not None:
                registered = register_contacts(target,report,contact_patches)
                mix["registered_contacts"] = registered
                contacts = axial_contacts(target,mix["k_W_mK"],registered)
                mix["contacts"] = properties["contacts"] = contacts
        if partitioned:
            if "relief" in report:
                _joint_mapping(mapping,report["relief"],len(materials),transverse)
        elif moving_faces:
            _relief_mapping(mapping)
        problem = dict(kind="thermal",grid=dict(mapping["grid"],**properties))
        if surface_patches is not None:
            from .hybrid_solid import surface_baths
            baths = surface_baths(target=target,solid=mechanics["solid"],
                                  moved=mechanics["sample_nodes_m"],patches=surface_patches)
            problem["convection"] = baths["convection"]
        result = solve(problem)
        # Update the sampling weights with the geometry but always start from cold dimensions.
        active = mechanics
        if reactions:
            from .hybrid_solid import contact_loads
            applied = contact_loads(solid=mechanics["solid"],contacts=registered,
                        layers=cold["tables"][0]["parameters"]["layers"],tolerance_m=mechanics["tolerance_m"])
            active = dict(mechanics,solid=applied.pop("solid"))
            mapping["thermal_mix"]["reactions"] = applied
        update = _return(cold,mapping,result["temperature_K"],materials,expansion_per_K,report,active,transverse,lead_materials,lead_transverse,finite_clad,lead_expansion_per_K,lead_mechanics)
        means = update["mean_K"]
        residual = max((abs(x-y) for x,y in zip(means,temperatures) if x is not None and y is not None),default=0.)
        if use_clad:
            residual = max(residual,max(abs(x-y) for x,y in zip(clad,update["clad_mean_K"]) if x is not None))
        if check_grid:
            # Different gradients at unchanged mean can still change deformation.
            grid_delta = (None if previous_grid is None else
                          max(abs(x-y) for x,y in zip(previous_grid,result["temperature_K"])))
            prior = previous_grid
            previous_grid = result["temperature_K"]
            if grid_delta is not None:
                residual = max(residual,grid_delta)
        if transverse and previous_columns is not None:
            residual = max(residual,max(abs(x-y) for a,b in zip(previous_columns,update["column_K"])
                                        for x,y in zip(a,b)))
        if previous_lead_columns is not None:
            residual = max(residual,max(abs(x-y) for side,row in previous_lead_columns.items()
                                        for x,y in zip(row,update["lead_column_K"][side])))
        if lead_K:
            residual = max(residual,max(abs(t-update["lead_K"][side][region])
                                        for side,row in lead_K.items() for region,t in row.items()))
        power_sections = mapping.get("slabs",mapping["sections"]) if partitioned else mapping["sections"]
        power_sections = power_sections+list(mapping.get("leads",{}).values())
        history.append(dict(input_K=temperatures,returned_K=means,residual_K=residual,
                            heat_W=math.fsum(mapping["covered_heat_W"]),
                            environment_W=math.fsum(result["environment_W"]),
                            outside_W=math.fsum(s["outside_W"] for s in power_sections)))
        if modal_return is not None:
            history[-1]["modal_return"] = loop
        if lead_transverse:
            history[-1]["input_lead_column_K"] = previous_lead_columns
            previous_lead_columns = update["lead_column_K"]
        if lead_K:
            history[-1].update(input_lead_K=lead_K,returned_lead_K=update["lead_K"])
            lead_K = update["lead_K"]
        if transverse:
            history[-1]["input_column_K"] = previous_columns
            previous_columns = update["column_K"]
        if use_clad:
            history[-1].update(input_clad_K=clad,returned_clad_K=update["clad_mean_K"])
            clad = update["clad_mean_K"]
        if check_grid:
            history[-1]["grid_delta_K"] = grid_delta
        motion_settled = True
        if stops is not None:
            closed = report.get("closed_layers",[])
            future = update["report"]["closed_layers"]
            motion_settled = closed==future
            if stops[0].get("nodal"):
                def active_nodes(model):
                    return [v["nodes"] for s in model.get("local_stops",[]) for v in s["nodes"] if v["closed"]]
                motion_settled = motion_settled and active_nodes(report)==active_nodes(update["report"])
                history[-1].update(active_nodes=active_nodes(report),next_active_nodes=active_nodes(update["report"]))
            history[-1].update(closed_layers=closed,next_closed_layers=future,
                               stops=update["shared_solid"]["stops"])
        if mechanics is not None:
            history[-1].update(mechanical_residual_N=update["mechanical"]["residual_N"])
            if moving_faces:
                profile = update["report"]["relief"]
                names = ["entrance_nm","exit_nm","planes_nm"]
                if "clad_sections" in profile:
                    names.append("clad_sections")
                if joint:
                    names.append("joints_nm")
                if "swept_faces_nm" in profile:
                    names.append("swept_faces_nm")
                motion_settled = all(profile[k]==report.get("relief",{}).get(k) for k in names)
                history[-1].update(relief=profile,faces_settled=motion_settled)
            else:
                history[-1]["spans_nm"] = [s["spans_nm"] for s in update["report"]["mechanics"]["sections"]]
        if follow_solid_m is not None:
            moved = update["mechanical"]["deformed_m"]
            delta = float(np.max(abs(np.asarray(moved)-update["sample_nodes_m"])))
            motion_settled = motion_settled and delta<=follow_solid_m
            target = thermal_box(initial_target,reference,moved)
            history[-1].update(node_delta_m=delta,next_target=target)
            if surface_patches is not None:
                history[-1]["surface_baths"] = baths
            mechanics = dict(mechanics,sample_nodes_m=moved)
        if contact_patches and any("boundary" in p for p in contact_patches):
            future = register_contacts(target,update["report"],contact_patches)
            same = [p.get("face") for p in registered]==[p.get("face") for p in future]
            same = same and all(a.get("polygon_m")==b.get("polygon_m") for a,b in zip(registered,future))
            same = same and all(abs(a["pressure_Pa"]-b["pressure_Pa"])<=a["pressure_law"]["tolerance_Pa"]
                                for a,b in zip(registered,future) if "pressure_law" in a)
            same = same and all(a["separated"]==b["separated"] and
                                abs(a["gap_m"]-b["gap_m"])<=a["pressure_law"]["unilateral"]["tolerance_m"]
                                for a,b in zip(registered,future) if "unilateral" in a.get("pressure_law",{}))
            motion_settled = motion_settled and same
            history[-1].update(contacts=registered,next_contacts=future,contacts_settled=same)
        planes = update["report"]["tables"][0].get("reference_planes_nm")
        if planes is not None and planes != receiver["reference_planes_nm"]:
            if not follow_exit or modal_return is not None:
                return dict(status="moved_exit",history=history,mapping=mapping,thermal=result,
                            report=report,returned=update)
            receiver["reference_planes_nm"] = planes
        settled = motion_settled and residual <= tolerance_K and (not check_grid or grid_delta is not None)
        if settled:
            if modal_return is not None:
                final = close(update["report"], means)
                update["modal_return"] = final
                if final["status"]!="computed":
                    return dict(status="incomplete",history=history,report=update["report"],modal_return=final)
                drive = dict(receiver,lines=final["loaded_lines"])
            check = assemble(report=update["report"],target=target,heat_fraction=heat_fraction,include_leads=bool(lead_K),**drive)
            if check["status"]!="mapped":
                return dict(status="incomplete",history=history,mapping=check,report=update["report"])
        if settled or step+1==max_steps:
            if check_grid and save_previous_grid:
                update["previous_grid_K"] = prior
            return dict(status="converged" if settled else "unresolved",
                        history=history,mapping=mapping,thermal=result,report=report,returned=update)
        temperatures,report = means,update["report"]
