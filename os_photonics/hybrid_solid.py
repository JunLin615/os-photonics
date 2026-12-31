"""Read linear tetrahedral bench solids into constrained guide sections."""
from itertools import combinations
import math

from .hybrid_mechanics import _array, np, solve


def _vertices(layer, center, axes, points, motion, cells, ids, tolerance):
    """Interpolate registered P1 motion on the padded lattice at section mid-z."""
    nx,ny,_ = layer["shape"]
    px,py = layer.get("padding",[0,0])
    pitch = np.asarray(layer["guide"]["core_nm"])*1e-9/[nx,ny]
    x,y = np.meshgrid((np.arange(nx+2*px+1)-px-nx/2)*pitch[0],
                      (np.arange(ny+2*py+1)-py-ny/2)*pitch[1])
    query = np.stack((x,y),axis=-1).reshape(-1,2) @ axes[:,:2].T + center
    moved = _sample(query,points,motion,cells,ids,tolerance,pitch)
    return (moved[:,:2]*1e9).reshape(*x.shape,2).tolist()


def _sample(query,points,motion,cells,ids,tolerance,pitch):
    moved = np.full_like(query,np.nan)
    for index in ids:
        cell = cells[index]
        a,b,c,d = points[cell]
        weights = np.linalg.solve(np.column_stack((b-a,c-a,d-a)),(query-a).T).T
        bary = np.column_stack((1-weights.sum(axis=1),weights))
        selected = np.min(bary,axis=1)>=-1e-12
        values = query[selected]+bary[selected] @ motion[cell]
        known = moved[selected]
        if np.any(abs(known-values)>max(tolerance,1e-12*pitch.max())):
            raise ValueError("discontinuous solid at sampling point")
        moved[selected] = values
    if not np.isfinite(moved).all():
        raise ValueError("solid must cover every sampling point")
    return moved


def relief(*, layer, solid, result, tolerance_m, origin_nm=0., snap_nm=None):
    """Sample axial displacement at both ends of each column of one straight section."""
    from .hybrid_sweep import relief as partition
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (any(o.get("kind")!="solid" or o.get("frame")!="bench" for o in (solid,result))
            or solid.get("order",1)!=1 or not math.isfinite(tolerance_m) or tolerance_m<0
            or not math.isfinite(origin_nm) or not 0<layer["length_nm"]<math.inf):
        raise ValueError("require a registered linear bench solid and positive reference length")
    count = len(solid["nodes_m"])
    points = _array(solid["nodes_m"],(count,3))
    motion = _array(result["displacement_m"],(count,3))
    if not np.allclose(points+motion,_array(result["deformed_m"],(count,3)),rtol=1e-13,atol=tolerance_m):
        raise ValueError("solid result does not match nodes")
    cells = np.asarray(solid["tetrahedra"])
    if (cells.ndim!=2 or cells.shape[1]!=4 or cells.dtype.kind not in "iu"
            or (cells<0).any() or (cells>=count).any()):
        raise ValueError("invalid tetrahedra")
    nx,ny,_ = layer["shape"]
    g = layer["guide"]
    angle = g.get("angle_rad",0)
    c,s = math.cos(angle), math.sin(angle)
    pitch = _array(g["core_nm"],(2,))*1e-9/[nx,ny]
    x,y = np.meshgrid((np.arange(nx)+.5-nx/2)*pitch[0],(np.arange(ny)+.5-ny/2)*pitch[1])
    xy = np.stack((c*x-s*y,s*x+c*y),axis=-1)+_array(g.get("center_nm",[0,0]),(2,))*1e-9
    query = np.empty((2,ny,nx,3))
    query[:,:,:,:2] = xy
    query[:,:,:,2] = np.array([origin_nm,origin_nm+layer["length_nm"]])[:,None,None]*1e-9
    moved = _sample(query.reshape(-1,3),points,motion,cells,range(len(cells)),
                    tolerance_m,pitch).reshape(query.shape)
    data = partition(layer=layer,entrance_nm=moved[0,:,:,2]*1e9,
                     exit_nm=moved[1,:,:,2]*1e9,snap_nm=snap_nm)
    data["ignored_transverse_nm"] = float(np.max(np.linalg.norm((moved-query)[...,:2],axis=-1))*1e9)
    return data


def _swept_faces(layers,solid,result,tolerance,snap,edges):
    """Track padded lattice vertices through deformed z, holding endpoints outside."""
    first = layers[0]
    nx,ny,nz = first["shape"]
    px,py = first.get("padding",[0,0])
    g = first["guide"]
    pitch = np.asarray(g["core_nm"])/[nx,ny]
    x,y = np.meshgrid((np.arange(nx+2*px+1)-px-nx/2)*pitch[0],
                      (np.arange(ny+2*py+1)-py-ny/2)*pitch[1])
    angle = g.get("angle_rad",0)
    c,s = math.cos(angle),math.sin(angle)
    xy = np.stack((c*x-s*y,s*x+c*y),axis=-1)+g.get("center_nm",[0,0])
    cuts = np.cumsum([0.]+[layer["length_nm"] for layer in layers])
    z = [0.]+[t for a,b in zip(cuts,cuts[1:]) for t in np.linspace(a,b,nz+1)[1:]]
    query = np.empty((len(z),*x.shape,3))
    query[...,:2] = xy
    query[...,2] = np.asarray(z)[:,None,None]
    cells = np.asarray(solid["tetrahedra"])
    moved = _sample(query.reshape(-1,3)*1e-9,np.asarray(solid["nodes_m"]),
                    np.asarray(result["displacement_m"]),cells,range(len(cells)),
                    tolerance,pitch*1e-9).reshape(query.shape)*1e9
    if np.any(np.diff(moved[...,2],axis=0)<=0):
        raise ValueError("deformed guide vertices must increase in z")
    # Snap transverse offsets, leaving the original pitch and angle intact.
    for a,b in zip(edges,edges[1:]):
        planes = np.linspace(a,b,nz+1)
        faces = np.empty((nz+1,*xy.shape))
        for j,i in np.ndindex(x.shape):
            track = moved[:,j,i]
            for axis in (0,1):
                faces[:,j,i,axis] = np.interp(planes,track[:,2],track[:,axis])
        if snap is not None:
            faces = xy+snap*np.rint((faces-xy)/snap)
        yield faces.tolist()


def finite_columns(layer, host):
    """Represent an explicit finite host inside a common infinite exterior."""
    nx,ny,_ = layer["shape"]
    px,py = layer.get("padding",[0,0])
    mask = np.asarray(layer.get("core_mask",np.ones((ny,nx),bool)))
    if (mask.shape!=(ny,nx) or mask.dtype.kind!="b" or not mask.any()
            or "column_index" in layer or "column_epsilon" in layer):
        raise ValueError("use a fresh lattice with a nonempty core mask")
    mask = np.pad(mask,((py,py),(px,px)))
    if mask.all():
        raise ValueError("finite cladding needs a hole or padding")
    if (not isinstance(host,list) or len(host)!=2
            or any(type(x) not in (int,float) or not math.isfinite(x) for x in host)
            or host[0]<=0 or host[1]<0):
        raise ValueError("give a passive finite host [n,k]")
    core = layer["guide"]["n_core"]
    if not isinstance(core,dict):
        core = [core,layer.get("k_core",0)]
    return [core if occupied else host for occupied in mask.ravel()]


def relief_stack(*, layers, solid, result, tolerance_m, snap_nm, sweep=False, track_clad=False, finite_clad=None):
    """Build a single axial partition of registered guides sharing deformed joints."""
    from copy import deepcopy
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if not layers:
        raise ValueError("supply at least one guide")
    if type(sweep)!=bool:
        raise ValueError("sweep must be boolean")
    if finite_clad is not None:
        if len(finite_clad)!=len(layers):
            raise ValueError("one finite host per section")
        for layer,host in zip(layers,finite_clad):
            finite_columns(layer,host)
        track_clad = True
    if track_clad and not sweep:
        raise ValueError("cladding tracking requires sweep")
    if len(layers)==1 and not sweep:
        return relief(layer=layers[0],solid=solid,result=result,tolerance_m=tolerance_m,snap_nm=snap_nm)
    first = layers[0]
    nx,ny,_ = first["shape"]
    px,py = first.get("padding",[0,0])
    masks = []
    profiles = []
    z = 0.
    for layer in layers:
        if (layer["shape"]!=first["shape"] or layer.get("padding",[0,0])!=[px,py]
                or layer.get("nodes",6)!=first.get("nodes",6)
                or layer.get("k_clad",0)!=first.get("k_clad",0)
                or {k:v for k,v in layer["guide"].items() if k!="n_core"} !=
                   {k:v for k,v in first["guide"].items() if k!="n_core"}):
            raise ValueError("use identical guide lattice, cladding and quadrature")
        profile = relief(layer=layer,solid=solid,result=result,tolerance_m=tolerance_m,
                         origin_nm=z,snap_nm=snap_nm)
        if profiles and profiles[-1]["exit_nm"]!=profile["entrance_nm"]:
            raise ValueError("guide faces do not share a joint")
        masks.append(np.asarray(layer.get("core_mask",np.ones((ny,nx),bool))))
        profiles.append(profile)
        z += layer["length_nm"]

    def index(layer,region):
        n = layer["guide"]["n_"+region]
        return n if isinstance(n,dict) else [n,layer.get("k_"+region,0)]

    heights = np.asarray([profiles[0]["entrance_nm"]]+[p["exit_nm"] for p in profiles])
    # Only a column's own endpoints can delimit its material.
    edges = np.unique(np.concatenate([heights[j:j+2,mask].ravel()
                                      for j,mask in enumerate(masks)]))
    if track_clad:
        # Sample the extended lattice at the same pitch, including padded cells.
        full = [np.pad(mask,((py,py),(px,px))) for mask in masks]
        spans = np.asarray(first["guide"]["core_nm"])/[nx,ny]*[nx+2*px,ny+2*py]
        expanded = []
        z = 0.
        for layer in layers:
            wide = dict(layer,shape=[nx+2*px,ny+2*py,layer["shape"][2]],
                        guide=dict(layer["guide"],core_nm=spans.tolist()))
            wide.pop("padding",None)
            wide.pop("core_mask",None)
            expanded.append(relief(layer=wide,solid=solid,result=result,tolerance_m=tolerance_m,
                                   origin_nm=z,snap_nm=snap_nm))
            z += layer["length_nm"]
        outer = np.asarray([expanded[0]["entrance_nm"]]+[p["exit_nm"] for p in expanded])
        # Keep the exact same snapped heights on a core/host transition.
        outer[:,py:py+ny,px:px+nx] = heights
        cuts = np.concatenate([outer[j:j+2,~mask].ravel()
                               for j,mask in enumerate(full)])
        edges = np.union1d(edges,cuts[(cuts>edges[0]) & (cuts<edges[-1])])
        cladding = []
    sections,owners = [],[]
    for a,b in zip(edges,edges[1:]):
        ids = np.full((ny,nx),-1)
        for j,(lo,hi) in enumerate(zip(heights,heights[1:])):
            ids[masks[j] & (lo<=a) & (hi>=b)] = j
        active = ids>=0
        if not active.any():
            raise ValueError("unoccupied slab between guide faces")
        segment = int(ids[active].min())
        slab = dict(deepcopy(layers[segment]),length_nm=float(b-a),core_mask=active.tolist())
        padded = np.pad(ids,((py,py),(px,px)),constant_values=-1).ravel().tolist()
        if sweep or ids[active].max()!=segment:
            slab["column_index"] = [index(layers[k],"core") if k>=0 else index(first,"clad")
                                    for k in padded]
        if track_clad:
            host = np.full(full[0].shape,-1)
            for j,(lo,hi) in enumerate(zip(outer,outer[1:])):
                host[~full[j] & (lo<=a) & (hi>=b)] = j
            cladding.append(host.ravel().tolist())
            if finite_clad is not None:
                for k,h in enumerate(cladding[-1]):
                    if h>=0:
                        slab["column_index"][k] = finite_clad[h]
        owners.append(padded)
        sections.append(slab)
    profile = dict(layers=sections,planes_nm=edges.tolist(),column_sections=owners,
                entrance_nm=heights[0].tolist(),exit_nm=heights[-1].tolist(),
                joints_nm=heights[1:-1].tolist(),
                ignored_transverse_nm=max(p["ignored_transverse_nm"] for p in profiles))
    if track_clad:
        profile["clad_sections"] = cladding
    if sweep:
        profile.pop("ignored_transverse_nm")
        meshes = list(_swept_faces(layers,solid,result,tolerance_m,snap_nm,edges))
        for slab,faces in zip(sections,meshes):
            slab["faces_nm"] = faces
        profile["swept_faces_nm"] = meshes
    return profile


def project(*, band, solid, result, groups, laws, tolerance_m, strain_kind, zero_shear_below=0., clip=False, spin=False, warp=False):
    """Volume mean strain and boundary triangle mean offsets on rectangular cores."""
    return _project(band=band, solid=solid, result=result, groups=groups, laws=laws,
                    tolerance_m=tolerance_m, strain_kind=strain_kind, zero_shear_below=zero_shear_below,
                    clip=clip, spin=spin, warp=warp, flat_faces=True)


def _project(*, band, solid, result, groups, laws, tolerance_m, strain_kind, flat_faces, origin_m=0.,
             zero_shear_below=0., clip=False, spin=False, warp=False):
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    layers = band["parameters"]["layers"]
    if (type(spin) is not bool or type(clip) is not bool or any(o.get("kind")!="solid" or o.get("frame")!="bench" for o in (solid,result))
            or solid.get("order",1)!=1 or strain_kind not in ("total","elastic")
            or len(groups)!=len(layers) or len(laws)!=len(layers)
            or not math.isfinite(zero_shear_below) or zero_shear_below<0
            or not math.isfinite(tolerance_m) or tolerance_m<0):
        raise ValueError("require matching linear bench solid, sections, strain kind and registration tolerance")
    n = len(solid["nodes_m"])
    points = _array(solid["nodes_m"],(n,3))
    motion = _array(result["displacement_m"],(n,3))
    if not np.allclose(points+motion,_array(result["deformed_m"],(n,3)),rtol=1e-13,atol=tolerance_m):
        raise ValueError("solid result does not match nodes")
    cells = solid["tetrahedra"]
    stress = _array(result["stress_Pa"],(len(cells),6))
    delta = _array(solid.get("delta_K",[0]*n),(n,))
    records,fields = [],[]
    used = set()
    z,prior = origin_m,0.
    for layer,ids,law in zip(layers,groups,laws):
        law = dict(law)
        clad = law.pop("clad", None)
        if clad is not None and (not clip or "column_index" not in layer or
                                 set(clad)!={"source","samples"}):
            raise ValueError("cladding requires clip=True, column_index and a separate coefficient table")
        if not ids or set(law)!={"source","samples"}:
            raise ValueError("supply solid cell indices and unstrained coefficient table per section")
        g = layer["guide"]
        angle = g.get("angle_rad",0)
        c,s = math.cos(angle),math.sin(angle)
        axes = np.array([[c,-s,0],[s,c,0],[0,0,1]])
        spans = np.array([*g["core_nm"],layer["length_nm"]])*1e-9
        if 2*tolerance_m>=min(spans):
            raise ValueError("tolerance cannot distinguish opposite faces")
        center = np.array([*g.get("center_nm",[0,0]),0])*1e-9
        center[2] = z+spans[2]/2
        z += spans[2]
        local = (points-center) @ axes
        columns = "column_index" in layer and clip
        if (type(warp) is not bool and warp!="axial") or (warp and not columns):
            raise ValueError("warp requires clip and column_index")
        masked = "core_mask" in layer or columns
        if masked:
            if not clip or "shape" not in layer:
                raise ValueError("require clip=True and shape for a sampled core")
            mask = (np.asarray(layer["core_mask"]) if "core_mask" in layer
                    else np.ones(layer["shape"][1::-1],dtype=bool))
            if (mask.dtype.kind!="b" or not mask.any()
                    or mask.shape!=tuple(layer["shape"][1::-1])):
                raise ValueError("require clip=True and a matching nonempty boolean core_mask")
            pitch = spans/[*layer["shape"][:2],1]
            if 2*tolerance_m>=min(pitch):
                raise ValueError("tolerance cannot distinguish masked columns")
            centers = np.array([[(i+.5)*pitch[0]-spans[0]/2,(j+.5)*pitch[1]-spans[1]/2,0.]
                                for j,i in np.argwhere(mask)])
            occupied = len(centers)
            if clad is not None:
                px,py = layer.get("padding",[0,0])
                other = np.argwhere(~np.pad(mask,((py,py),(px,px))))
                if not len(other):
                    raise ValueError("cladding requires holes or padding")
                extra = [[(i+.5-px)*pitch[0]-spans[0]/2,(j+.5-py)*pitch[1]-spans[1]/2,0.]
                         for j,i in other]
                centers = np.vstack((centers,extra))
            boxes = np.zeros(len(centers))
            side_areas = np.zeros((len(centers),3,2))
            gradient = np.zeros((3,3))
            if columns:
                strains = np.zeros((len(centers),3,3))
        faces = {}
        volume = 0.
        rotation = 0.
        average = np.zeros((3,3))
        thermal = 0.
        sigma = np.zeros(6)
        areas = np.zeros((3,2))
        offsets = np.zeros_like(areas)
        contributions = []
        if clip:
            used.clear()  # One host element may intersect multiple guide sections.
        for index in ids:
            if type(index) is not int or not 0<=index<len(cells) or index in used:
                raise ValueError("unique tetrahedron indices required")
            used.add(index)
            cell = cells[index]
            if not clip and np.any(abs(local[cell])>spans/2+tolerance_m):
                raise ValueError("tetrahedron outside core")
            x = points[cell]
            u = motion[cell]
            dx = x[1:]-x[0]
            grad = np.linalg.solve(dx,u[1:]-u[0])
            v = abs(np.linalg.det(dx))/6
            if clip:
                from .guide_overlap import intersect
                if masked:
                    v = 0.
                    for j,origin in enumerate(centers):
                        overlap = intersect(local[cell]-origin,u,pitch,axes)
                        if overlap is None:
                            continue
                        part,area,integral = overlap
                        if columns:
                            strain = (grad+grad.T)/2
                            if strain_kind=="elastic":
                                mat = solid["materials"][solid["material_ids"][index]]
                                strain -= np.eye(3)*mat.get("alpha_per_K",0)*delta[cell].mean()
                            strains[j] += part*strain
                        boxes[j] += part
                        side_areas[j] += area
                        if j>=occupied:
                            continue  # The cladding must not move the fitted core frame.
                        areas += area
                        offsets += integral
                        v += part
                    if not v:
                        continue
                    gradient += v*grad
                else:
                    overlap = intersect(local[cell],u,spans,axes)
                    if overlap is None:
                        continue
                    v,area,integral = overlap
                    areas += area
                    offsets += integral
                contributions.append([index,float(v)])
            volume += v
            rotation += v*(grad[0,1]-grad[1,0])/2
            average += v*(grad+grad.T)/2
            sigma += v*stress[index]
            material = solid["materials"][solid["material_ids"][index]]
            thermal += v*material.get("alpha_per_K",0)*delta[cell].mean()
            if clip:
                continue
            for face in combinations(sorted(cell),3):
                faces[face] = faces.get(face,0)+1
        for face,count in faces.items():
            if count==2:
                continue
            ids3 = list(face)
            side = np.argwhere(np.all(abs(local[ids3,:,None]-spans[:,None]*np.array([-.5,.5]))<=tolerance_m,axis=0))
            if count!=1 or len(side)!=1:
                raise ValueError("unregistered or internal boundary triangle")
            axis,end = side[0]
            a,b,d = points[ids3]
            area = np.linalg.norm(np.cross(b-a,d-a))/2
            areas[axis,end] += area
            offsets[axis,end] += area*(motion[ids3].mean(axis=0) @ axes[:,axis])
        expected = spans.prod()
        if masked:
            if (not np.allclose(boxes,pitch.prod(),rtol=1e-8,atol=0)
                    or not np.allclose(side_areas,pitch.prod()/pitch[:,None],rtol=1e-8,atol=0)):
                raise ValueError("incomplete masked column volume or face area")
            offsets /= areas
            # Fit a single translating, stretching frame over occupied columns.
            # Remove the affine motion due to the off-centre mask centroid.
            local_grad = axes.T @ (gradient/volume) @ axes
            shift = offsets[:2].mean(axis=1) - (centers[:occupied].mean(axis=0) @ local_grad)[:2]
            extension = spans[:2]*local_grad.diagonal()[:2]
            offsets[:2] = shift[:,None]+extension[:,None]*[-.5,.5]
        else:
            if (not np.isclose(volume,expected,rtol=1e-8,atol=0)
                    or not np.allclose(areas,expected/spans[:,None],rtol=1e-8,atol=0)):
                raise ValueError("incomplete reference box volume or face area")
            offsets /= areas
        raw = offsets.tolist()
        if flat_faces:
            if abs(offsets[2,0]-prior)>tolerance_m:
                raise ValueError("incompatible axial displacement")
            offsets[2,0] = prior
            prior = offsets[2,1]
        total = average/volume
        elastic = total-np.eye(3)*(thermal/volume)
        active = (total if strain_kind=="total" else elastic).copy()
        active[(abs(active)<zero_shear_below) & ~np.eye(3,dtype=bool)] = 0
        records.append(dict(face_m=offsets.tolist(),photoelastic=dict(law,strain=active.tolist())))
        fields.append(dict(volume_m3=float(volume),face_m=raw,total=total.tolist(),elastic=elastic.tolist(),
                           stress_Pa=(sigma/volume).tolist(),free_thermal_strain=float(thermal/volume)))
        if masked:
            fields[-1].update(column_volume_m3=boxes[:occupied].tolist(),
                              column_center_local_m=centers[:occupied].tolist())
        if columns:
            strains /= boxes[:,None,None]
            strains[(abs(strains)<zero_shear_below) & ~np.eye(3,dtype=bool)] = 0
            records[-1]["column_strain"] = fields[-1]["column_strain"] = strains[:occupied].tolist()
            if clad is not None:
                local = strains[occupied:].tolist()
                fields[-1].update(clad_strain=local,clad_volume_m3=boxes[occupied:].tolist(),
                                  clad_center_local_m=centers[occupied:].tolist())
                records[-1]["photoelastic"]["clad"] = dict(clad,strains=local)
        if warp=="axial":
            planes = np.linspace(-.5,.5,layer["shape"][2]+1)
            records[-1]["faces_nm"] = [
                _vertices(layer,center+[0.,0.,t*spans[2]],axes,points,motion,cells,ids,tolerance_m)
                for t in planes]
        elif warp:
            vertices = _vertices(layer,center,axes,points,motion,cells,ids,tolerance_m)
            records[-1]["vertices_nm"] = vertices
        if spin:
            records[-1]["spin_rad"] = fields[-1]["spin_rad"] = float(rotation/volume)
        if clip:
            fields[-1]["cell_overlap_m3"] = contributions
    return dict(sections=records,fields=fields,strain_kind=strain_kind,tolerance_m=tolerance_m,
                zero_shear_below=zero_shear_below,**({"clip":True} if clip else {}))


def return_band(**request):
    """Read a saved Physics solve without importing Physics."""
    projection = project(**request)
    if "sections" not in projection:
        return projection
    report = solve(band=request["band"],sections=projection["sections"])
    report["solid_projection"] = projection
    return report


def _joint_laws(params,profile,body,result,projection):
    """Clip reference columns once, then follow their material owners across slabs."""
    from copy import deepcopy
    original = deepcopy(params)
    active = []
    for layer in original["layers"]:
        nx,ny,_ = layer["shape"]
        px,py = layer.get("padding",[0,0])
        mask = np.asarray(layer.get("core_mask",np.ones((ny,nx),bool)))
        ids = np.flatnonzero(np.pad(mask,((py,py),(px,px))).ravel())
        active.append(ids)
        # project uses column_index presence to request local column strains.
        layer["column_index"] = [None]*((nx+2*px)*(ny+2*py))
    # Joint geometry already uses the same sampled face on each side.
    # Averages over two different subsets of that face need not coincide.
    evidence = _project(band=dict(parameters=original),solid=body,result=result,
                        clip=True,flat_faces=False,**projection)
    evidence["geometry"] = "relief_stack"
    laws,hosts = [],[]
    for row,ids,layer in zip(evidence["sections"],active,original["layers"]):
        law = dict(row["photoelastic"])
        host = dict(law.pop("clad",{}))
        strains = host.pop("strains",[])
        holes = np.setdiff1d(np.arange(len(layer["column_index"])),ids)
        hosts.append({int(k):dict(host,strain=e) for k,e in zip(holes,strains)})
        laws.append({int(k):dict(law,strain=e)
                     for k,e in zip(ids,row["column_strain"])})
    for i,(slab,owners) in enumerate(zip(profile["layers"],profile["column_sections"])):
        slab["photoelastic"] = dict(core_laws=[laws[owner][k] for k,owner in enumerate(owners)
                                                if owner>=0])
        if "clad_sections" in profile:
            slab["photoelastic"]["clad_laws"] = [
                hosts[h].get(k) if h>=0 else None
                for k,h in enumerate(profile["clad_sections"][i]) if owners[k]<0]
    return evidence


def fitted_return(*, band, solid, result, tolerance_m, laws=None):
    """Sample bench displacement on fitted prisms and rerun at shared axial planes."""
    from copy import deepcopy
    from .hybrid_band import solve as scatter
    from .hybrid_facet import _inside
    from .port_receiver import _areas
    if (any(o.get("kind")!="solid" or o.get("frame")!="bench" for o in (solid,result))
            or solid.get("order",1)!=1 or not math.isfinite(tolerance_m) or tolerance_m<0):
        raise ValueError("use linear bench tetrahedra and nonnegative tolerance_m")
    points = _array(solid["nodes_m"],(len(solid["nodes_m"]),3))
    motion = _array(result["displacement_m"],points.shape)
    if not np.allclose(points+motion,_array(result["deformed_m"],points.shape),
                       rtol=1e-13,atol=tolerance_m):
        raise ValueError("solid result does not match nodes")
    cells = solid["tetrahedra"]
    request = deepcopy(band)
    layers = request["parameters"]["layers"]
    if not layers or (laws is not None and len(laws)!=len(layers)):
        raise ValueError("one optional fitted law pair per layer")
    edges = np.cumsum([0.]+[layer["length_nm"] for layer in layers])
    shifts = [[] for _ in edges]
    fields = []
    for index,layer in enumerate(layers):
        if "vertices_nm" not in layer or "column_index" not in layer:
            raise ValueError("use fitted transverse columns throughout")
        nx,ny,nz = layer["shape"]
        px,py = layer.get("padding",[0,0])
        nx,ny = nx+2*px,ny+2*py
        mesh = _array(layer.pop("vertices_nm"),(ny+1,nx+1,2))*1e-9
        z = np.linspace(edges[index],edges[index+1],nz+1)*1e-9
        xyz = np.empty((nz+1,ny+1,nx+1,3))
        xyz[...,:2] = mesh
        xyz[...,2] = z[:,None,None]
        moved = _sample(xyz.reshape(-1,3),points,motion,cells,range(len(cells)),
                        tolerance_m,np.ptp(mesh,axis=(0,1))).reshape(xyz.shape)
        layer["faces_nm"] = (moved[...,:2]*1e9).tolist()
        delta = moved-xyz
        areas = np.asarray(list(_areas(mesh,nx,ny)))
        means = np.zeros(nz+1)
        strain = []
        residual = []
        for k,area in enumerate(areas):
            j,i = divmod(k,nx)
            pos = xyz[:,j:j+2,i:i+2]
            disp = delta[:,j:j+2,i:i+2]
            means += area*disp[...,2].mean(axis=(1,2))
            # Least squares on each column's sampled nodes, exact for affine motion.
            x = pos.reshape(-1,3)
            u = disp.reshape(-1,3)
            a,b = x-x.mean(axis=0),u-u.mean(axis=0)
            gradient,_,rank,_ = np.linalg.lstsq(a,b,rcond=None)
            if rank!=3:
                raise ValueError("unresolved fitted column strain")
            strain.append(((gradient+gradient.T)/2).tolist())
            residual.append(float(abs(a@gradient-b).max()))
        means /= areas.sum()
        shifts[index].append(means[0])
        shifts[index+1].append(means[-1])
        if laws is not None:
            pair = laws[index]
            if set(pair)!={"core","clad"} or any(
                    set(v)!={"source","samples"} for v in pair.values()):
                raise ValueError("supply core and clad coefficient tables")
            layer["photoelastic"] = {
                key+"_laws":[dict(pair[key],strain=e) for k,e in enumerate(strain)
                              if _inside(layer,k%nx,k//nx)==(key=="core")]
                for key in pair}
        fields.append(dict(column_total_strain=strain,fit_residual_m=residual,
                           axial_min_m=delta[...,2].min(axis=(1,2)).tolist(),
                           axial_max_m=delta[...,2].max(axis=(1,2)).tolist(),
                           axial_average_m=means.tolist()))
    if max(abs(fields[0][name][0]) for name in ("axial_min_m","axial_max_m"))>tolerance_m:
        raise ValueError("fix the fitted inlet in z")
    shared = np.array([np.mean(row) for row in shifts])
    shared[0] = 0.
    planes = edges+shared*1e9
    if np.any(np.diff(planes)<=0):
        raise ValueError("folded axial planes")
    for i,(layer,field) in enumerate(zip(layers,fields)):
        layer["length_nm"] = float(planes[i+1]-planes[i])
        # Local bounding spans across all faces of the fitted core block.
        px,py = layer.get("padding",[0,0])
        nx,ny,_ = layer["shape"]
        angle = layer["guide"].get("angle_rad",0.)
        c,s = math.cos(angle),math.sin(angle)
        core = np.asarray(layer["faces_nm"])[:,py:py+ny+1,px:px+nx+1] @ [[c,-s],[s,c]]
        field["spans_nm"] = [*np.ptp(core,axis=(0,1,2)).tolist(),layer["length_nm"]]
        flat = np.linspace(shared[i],shared[i+1],layer["shape"][2]+1)
        field["flattening_max_m"] = float(max(abs(flat-field[name]).max()
                                           for name in ("axial_min_m","axial_max_m")))
    report = scatter(**request)
    report["mechanics"] = dict(frame="bench",geometry="fitted",planes_nm=planes.tolist(),
                               sections=fields,reference=band["parameters"])
    return report


def _thermal_solid(grid, temperature_K, solid, stress_free_K, sample_nodes_m, tol):
    from os_physics import solve as physics
    from itertools import product
    if (grid["frame"]!="bench" or "delta_K" in solid or not math.isfinite(stress_free_K)
            or stress_free_K<=0):
        raise ValueError("require bench grid, stress-free K and a solid without delta_K")
    shape = np.array(grid["shape"])
    values = _array(temperature_K,(math.prod(grid["shape"]),)).reshape(tuple(shape),order="F")
    pitch = np.asarray(grid["spacing_m"])
    nodes = solid["nodes_m"] if sample_nodes_m is None else sample_nodes_m
    xyz = _array(nodes,(len(solid["nodes_m"]),3))-grid["origin_m"]
    if np.any(xyz < -tol) or np.any(xyz > pitch*shape+tol):
        raise ValueError("solid vertex outside thermal grid")
    fractional = np.clip(xyz/pitch-.5,0,shape-1)
    base = fractional.astype(int)
    part = fractional-base
    nodal = np.zeros(len(base))
    for corner in product((0,1),repeat=3):
        ids = np.minimum(base+corner,shape-1)
        nodal += np.prod(np.where(corner,part,1-part),axis=1)*values[tuple(ids.T)]
    body = dict(solid,delta_K=(nodal-stress_free_K).tolist())
    result = physics(body)
    return body,result,nodal,nodes


def thermal_return(*, band, grid, temperature_K, solid, stress_free_K, sample_nodes_m=None, relief_snap_nm=None, relief_sweep=False, fitted=False, **projection):
    """Sample bench cell temperatures at reference or moved vertices and solve a linear solid."""
    if set(projection)-{"groups","laws","tolerance_m","strain_kind","zero_shear_below","clip","spin","warp"}:
        raise ValueError("unknown solid projection option")
    tol = projection["tolerance_m"]
    body,result,nodal,nodes = _thermal_solid(grid,temperature_K,solid,stress_free_K,sample_nodes_m,tol)
    if fitted:
        if (fitted is not True or relief_snap_nm is not None or relief_sweep
                or set(projection)-{"tolerance_m","laws"}):
            raise ValueError("fitted mechanics takes tolerance_m and optional laws")
        report = fitted_return(band=band,solid=body,result=result,**projection)
    elif relief_snap_nm is None:
        if relief_sweep:
            raise ValueError("relief_sweep needs relief_snap_nm")
        report = return_band(band=band,solid=body,result=result,**projection)
    else:
        from .hybrid_band import solve as scatter
        params = band["parameters"]
        strain = set(projection)!={"tolerance_m"}
        if (not params["layers"] or params["polarization"]!="both"
                or (strain and (not relief_sweep or set(projection)-{"zero_shear_below"}!=
                                {"tolerance_m","groups","laws","strain_kind"}))):
            raise ValueError("use both sectors and tolerance_m, optionally groups, laws and strain_kind with relief_sweep")
        layers = [dict(layer) for layer in params["layers"]]
        columns = [layer.pop("column_index",None) for layer in layers]
        transverse = any(row is not None for row in columns)
        if transverse and (not relief_sweep or any(row is None for row in columns)):
            raise ValueError("use column feedback on every swept section")
        profile = relief_stack(layers=layers,solid=body,result=result,
                         tolerance_m=tol,snap_nm=relief_snap_nm,sweep=relief_sweep,
                         track_clad=transverse or any("clad" in law for law in projection.get("laws",[])))
        if transverse:
            for slab,cores,hosts in zip(profile["layers"],profile["column_sections"],profile["clad_sections"]):
                for j,(core,host) in enumerate(zip(cores,hosts)):
                    owner = max(core,host)
                    if owner>=0:
                        slab["column_index"][j] = columns[owner][j]
        if profile["planes_nm"][0]!=0:
            raise ValueError("relief requires first occupied entrance at bench z=0 after snapping")
        if strain:
            evidence = _joint_laws(params,profile,body,result,projection)
        sections = profile.pop("layers")
        report = scatter(**dict(band,parameters=dict(params,layers=sections)))
        report["relief"] = profile
        if strain:
            report["solid_projection"] = evidence
    return dict(report=report,solid=body,mechanical=result,nodal_K=nodal.tolist(),
                **({"sample_nodes_m":nodes} if sample_nodes_m is not None else {}))


def thermal_box(target, reference, moved):
    """Move six box faces with extrema of a linear solid, preserving margins."""
    x = _array(reference,(len(reference),3))
    y = _array(moved,x.shape)
    origin = np.asarray(target["origin_m"])+(y.min(axis=0)-x.min(axis=0))
    spacing = np.asarray(target["spacing_m"])+(np.ptp(y,axis=0)-np.ptp(x,axis=0))/target["shape"]
    if np.any(spacing<=0):
        raise ValueError("collapsed thermal box")
    return dict(target,origin_m=origin.tolist(),spacing_m=spacing.tolist())


def slices(*, band, mechanics, counts, materials=None, finite_clad=None, section_k_W_mK=None):
    """Resolve bending and twist along the bench axis by clipping the same solid anew."""
    from copy import deepcopy
    model = deepcopy(band)
    layers = model["parameters"]["layers"]
    if not isinstance(counts,list) or len(counts)!=len(layers):
        raise ValueError("supply an axial partition per original section")
    refined,owners = [],[]
    for i,(layer,partition) in enumerate(zip(layers,counts)):
        length = layer["length_nm"]
        if type(partition) is int and partition>0:
            spans = [length/partition]*partition
        elif (isinstance(partition,dict) and set(partition)=={"cuts_nm"}
              and isinstance(partition["cuts_nm"],list)):
            cuts = [0.,*partition["cuts_nm"],length]
            if (any(type(z) not in (int,float) or not math.isfinite(z) for z in cuts)
                    or any(a>=b for a,b in zip(cuts,cuts[1:]))):
                raise ValueError("cuts_nm must increase strictly inside the original section")
            spans = [b-a for a,b in zip(cuts,cuts[1:])]
        else:
            raise ValueError("positive slice count or cuts_nm required per original section")
        for span in spans:
            refined.append(dict(deepcopy(layer),length_nm=span))
            owners.append(i)
    model["parameters"]["layers"] = refined

    def repeat(items):
        if len(items)!=len(counts):
            raise ValueError("one item per original section")
        return [deepcopy(items[i]) for i in owners]

    projection = dict(mechanics)
    if mechanics.get("relief_snap_nm") is None:
        projection.update(clip=True,spin=True)
    for key in ("groups","laws"):
        if key in mechanics:
            projection[key] = repeat(mechanics[key])
    result = dict(band=model,mechanics=projection)
    if materials is not None:
        result["materials"] = repeat(materials)
    if finite_clad is not None:
        result["finite_clad"] = repeat(finite_clad)
    if section_k_W_mK is not None:
        result["section_k_W_mK"] = repeat(section_k_W_mK)
    return result


def surface_baths(*, target, solid, moved, patches):
    """Clip moving P1 boundary triangles into cell-centred convection links."""
    from collections import Counter
    from .hybrid_heat import _clip
    boundary = Counter(face for tet in solid["tetrahedra"] for face in combinations(sorted(tet),3))
    nodes = _array(moved,(len(solid["nodes_m"]),3))
    pitch = np.asarray(target["spacing_m"])
    shape = np.asarray(target["shape"])
    if (solid["frame"]!="bench" or target["frame"]!="bench" or solid.get("order",1)!=1
            or not isinstance(patches,list) or not patches):
        raise ValueError("require linear bench solid, bench target and surface patches")
    points = (nodes-target["origin_m"])/pitch
    links,records = [],[]
    for patch in patches:
        if set(patch)!={"triangles","h_W_m2K","ambient_K"} or not patch["triangles"]:
            raise ValueError("supply surface triangles, film coefficient and ambient")
        h,t = patch["h_W_m2K"],patch["ambient_K"]
        if any(type(x) not in (int,float) or not math.isfinite(x) or x<=0 for x in (h,t)):
            raise ValueError("require positive film coefficient and ambient")
        areas = {}
        for tri in patch["triangles"]:
            if any(type(i) is not int for i in tri) or boundary.pop(tuple(sorted(tri)),0)!=1:
                raise ValueError("unique exterior triangles required")
            xyz = points[tri]
            if np.any(xyz<-1e-12) or np.any(xyz>shape+1e-12):
                raise ValueError("surface outside thermal target")
            poly = np.clip(xyz,0,shape).tolist()
            pieces = [(0,poly)]
            stride = 1
            for axis,count in enumerate(shape):
                split = []
                for index,polygon in pieces:
                    values = [v[axis] for v in polygon]
                    # A coplanar polygon belongs to exactly one cell.
                    lo = min(math.floor(min(values)),int(count)-1)
                    hi = min(math.floor(max(values)),int(count)-1)
                    for j in range(lo,hi+1):
                        cut = _clip(_clip(polygon,axis,j,1),axis,j+1,-1)
                        if len(cut)>=3:
                            split.append((index+j*stride,cut))
                pieces = split
                stride *= int(count)
            for index,polygon in pieces:
                edges = (np.asarray(polygon[1:])-polygon[0])*pitch
                area = float(np.linalg.norm(np.cross(edges[:-1],edges[1:]).sum(axis=0))/2)
                if area:
                    areas[index] = areas.get(index,0.)+area
        if not areas:
            raise ValueError("collapsed surface patch")
        links.extend([i,h*a,t] for i,a in areas.items())
        records.append(dict(area_m2=math.fsum(areas.values()),cells_m2=[[i,a] for i,a in areas.items()]))
    return dict(convection=links,patches=records)


def contact_loads(*, solid, contacts, layers, tolerance_m):
    """Apply axial fixture reactions to cold P1 faces without accumulating iterations."""
    from collections import Counter
    from .patch_loads import patch_loads
    from .triangle_pupil import _faces
    nodes = solid["nodes_m"]
    if solid["frame"]!="bench" or solid.get("order",1)!=1 or not 0<=tolerance_m<math.inf:
        raise ValueError("require linear bench solid and a finite registration tolerance")
    boundary = Counter(face for tet in solid["tetrahedra"] for face in combinations(sorted(tet),3))
    loads = np.zeros((len(nodes),3))
    records = []
    for index,patch in enumerate(contacts):
        if "reaction_triangles" not in patch:
            continue
        if "reaction_z_N" not in patch or "column_ji" in patch or "boundary" not in patch:
            raise ValueError("reaction triangles require unilateral fixed-footprint contacts")
        z = 1e-9*math.fsum(layer["length_nm"] for layer in layers[:patch["boundary"]])
        triangles = []
        for ids,xyz,edges in _faces(nodes,patch["reaction_triangles"]):
            if boundary[tuple(sorted(ids))]!=1 or any(abs(p[2]-z)>tolerance_m for p in xyz):
                raise ValueError("require exterior triangles at the cold junction")
            triangles.append(ids if edges[-1]>0 else ids[::-1])
        height = nodes[triangles[0][0]][2]
        if "polygon_m" in patch:
            polygon = patch["polygon_m"]
        else:
            a,b,c,d = patch["xy_m"]
            polygon = [(a,b),(c,b),(c,d),(a,d)]
        pressure = patch["reaction_z_N"]/patch["projected_area_m2"]
        data = patch_loads(source=patch["pressure_law"]["source"],normal_z=1,origin_m=[0,0,0],
            footprint=dict(frame="bench",nodes_m=[[x,y,height] for x,y in polygon],
                           triangles=[[0,1,2],[0,2,3]]),
            receiver=dict(frame="bench",nodes_m=nodes,triangles=triangles),
            traction_Pa=[[0,0,pressure]]*4,flux_W_m2=[0]*4)
        if data["status"]!="full":
            raise ValueError("reaction triangles must cover the full footprint")
        loads += data["nodal_reference"]["loads_N"]
        records.append(dict(index=index,force_N=data["mapped"]["force_N"],moment_Nm=data["mapped"]["moment_Nm"]))
    initial = solid.get("loads_N")
    total = loads if initial is None else loads+_array(initial,loads.shape)
    return dict(solid=dict(solid,loads_N=total.tolist()),reaction_loads_N=loads.tolist(),patches=records)
