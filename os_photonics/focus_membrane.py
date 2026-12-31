"""Finite patterned coatings in front of a planar support, bench +z outward."""
from math import isfinite


def expand(case,line_laws,*,pitch_nm,origin_xy_nm,bottom_nm,counts,line_indices):
    """Build disjoint dipoles with exact local base heights and integer layers."""
    if len(line_indices)!=len(case) or len(line_laws)!=len(case):
        raise ValueError("require matching spectral arrays")
    sites = _film_sites(pitch_nm,origin_xy_nm,bottom_nm,counts)
    cases,profiles = [],[]
    for c,laws,indices in zip(case,line_laws,line_indices):
        split = len(c["support_layers"])
        if (len(indices)!=len(counts) or len(laws)!=split+len(counts)
                or "cells" in c or "pitch_nm" in c):
            raise ValueError("use one index and thermal law per membrane layer, no extra cells")
        cells = [dict(n=indices[s["layer"]],center_nm=s["center_nm"]) for s in sites]
        profiles.append(laws[:split]+[laws[split+s["layer"]] for s in sites])
        cases.append(dict(c,cells=cells,pitch_nm=pitch_nm))
    return cases,profiles,sites


def support(case,line_laws,*,pitch_nm,origin_nm,material_ids,line_indices):
    """Append a finite 3-D support to the joint dipole system above z=0."""
    if not case or len(line_indices)!=len(case) or len(line_laws)!=len(case) or not line_indices[0]:
        raise ValueError("require matching spectral arrays")
    count = len(line_indices[0])
    sites = _support_sites(pitch_nm,origin_nm,material_ids,count)
    cases,profiles = [],[]
    for c,laws,indices in zip(case,line_laws,line_indices):
        cells = c.get("cells",[])
        split = len(c["support_layers"])+len(cells)
        if (len(indices)!=count or len(laws)!=split+count
                or c.get("pitch_nm",pitch_nm)!=pitch_nm):
            raise ValueError("use a common pitch and append one law per support material")
        extra = [dict(n=indices[s["material"]],center_nm=s["center_nm"]) for s in sites]
        cases.append(dict(c,pitch_nm=pitch_nm,cells=cells+extra))
        profiles.append(laws[:split]+[laws[split+s["material"]] for s in sites])
    return cases,profiles,sites


def backing(case,line_laws,*,layers,pitch_nm,origin_xy_nm,shape_xy):
    """Replace a finite top portion of the planar stack, keeping original bench coordinates."""
    nx,ny = shape_xy
    x0,y0 = origin_xy_nm
    if (not all(type(n)==int and n>0 for n in (nx,ny,layers))
            or not 0<pitch_nm<float("inf") or not all(map(isfinite,(x0,y0)))
            or layers>=len(case[0]["support_layers"])):
        raise ValueError("require a finite backing footprint and remaining planar substrate")
    sites = []
    depth = 0.
    for j,row in enumerate(case[0]["support_layers"][:layers]):
        d = row["thickness_nm"]
        count = round(d/pitch_nm)
        if count<=0 or abs(count*pitch_nm-d)>1e-12*pitch_nm:
            raise ValueError("backing thickness must be a positive multiple of pitch")
        for k in range(count):
            for y in range(ny):
                for x in range(nx):
                    center = [x0+x*pitch_nm,y0+y*pitch_nm,-depth-(k+.5)*pitch_nm]
                    sites.append(dict(layer=j,ijk=[x,y,k],center_nm=center))
        depth += d
    cases,profiles = [],[]
    for c,laws in zip(case,line_laws):
        rows = c["support_layers"]
        cells = c.get("cells",[])
        if (len(laws)!=len(rows)+len(cells) or c.get("pitch_nm",pitch_nm)!=pitch_nm
                or any("n_z" in r or "dn_z_dK" in law for r,law in zip(rows[:layers],laws))):
            raise ValueError("use isotropic backing layers with matched pitch and one law each")
        extra = [dict(n=rows[s["layer"]]["n"],center_nm=s["center_nm"]) for s in sites]
        cases.append(dict(c,support_layers=rows[layers:],pitch_nm=pitch_nm,cells=cells+extra))
        profiles.append(laws[layers:]+[laws[s["layer"]] for s in sites])
    return cases,profiles,sites,depth


def shift_origin(c,depth):
    """Move the optical origin to the exposed substrate, preserving receiver reference planes."""
    from .focus_columns import translated
    cells = [dict(cell,center_nm=[x,y,z+depth]) for cell in c["cells"]
             for x,y,z in [cell["center_nm"]]]
    out = dict(c,cells=cells,near_nm=[[x,y,z+depth] for x,y,z in c["near_nm"]])
    if "receivers" in c:
        out["receivers"] = [translated(r,-depth) if r["side"]=="front" else r
                            for r in c["receivers"]]
    return out


def _columns_z(entries,background):
    """Partition a cut cell at every footprint edge before combining normal paths."""
    def intervals(axis):
        points = {0.,1.}
        for box,_ in entries:
            i,a,b = box[axis]
            points.update([a-i,b-i])
        edges = sorted(points)
        return zip(edges,edges[1:])
    paths = []
    for x,u in intervals(0):
        for y,v in intervals(1):
            lengths = {}
            for box,name in entries:
                (i,a,b),(j,c,d),(_,lo,hi) = box
                if a-i<=x and u<=b-i and c-j<=y and v<=d-j:
                    lengths[name] = lengths.get(name,0.)+(hi-lo)
            fill = 1-sum(lengths.values())
            if fill>1e-14:
                lengths[background] = lengths.get(background,0.)+fill
            paths.append(((u-x)*(v-y),tuple(sorted(lengths.items()))))
    return tuple(paths)


def _blend(materials,parts,paths=None,fast=None):
    """Volume mixing on common piecewise-linear temperature intervals."""
    from csv import DictReader
    from io import StringIO
    from bisect import bisect_right
    from math import fsum

    def table(name,key):
        spec = materials[name][key]
        reader = DictReader(StringIO(spec["csv_text"]))
        if set(reader.fieldnames)!={"T_K",key} or not spec["source"].strip():
            raise ValueError("mixed cells require sourced scalar Kelvin tables")
        rows = [(float(r["T_K"]),float(r[key])) for r in reader]
        if (len(rows)<2 or any(not 0<x<float("inf") for r in rows for x in r)
                or any(a[0]>=b[0] for a,b in zip(rows,rows[1:]))):
            raise ValueError("require positive values and increasing temperature")
        return list(zip(*rows))

    def mix(key,weights):
        tables = [table(name,key) for name,_ in parts]
        lo = max(t[0] for t,_ in tables)
        hi = min(t[-1] for t,_ in tables)
        if lo>=hi:
            raise ValueError("no shared temperature interval")
        knots = sorted({x for t,_ in tables for x in t if lo<=x<=hi})
        def interp(t,y,x):
            i = min(len(t)-1,bisect_right(t,x))
            return y[i-1]+(x-t[i-1])/(t[i]-t[i-1])*(y[i]-y[i-1])
        normal = paths and key=="k_W_mK"
        text = "T_K,kx_W_mK,ky_W_mK,kz_W_mK\n" if normal else f"T_K,{key}\n"
        for x in knots:
            value = fsum(w*interp(t,y,x) for w,(t,y) in zip(weights,tables))
            if normal:
                k = {name:interp(t,y,x) for (name,_),(t,y) in zip(parts,tables)}
                kz = fsum(area/fsum(length/k[name] for name,length in path)
                          for area,path in paths)
                if fast is not None:
                    kz = fast
                text += f"{x},{value},{value},{kz}\n"
            else:
                text += f"{x},{value}\n"
        return dict(source=(f"z series {paths} " if normal else "volume mixture of ")+repr([(name,f,materials[name][key]["source"])
                                                     for name,f in parts]),csv_text=text)
    storage = {"density_kg_m3","cp_J_kgK"}
    if any(set(materials[name]) not in ({"k_W_mK"},{"k_W_mK"}|storage) for name,_ in parts):
        raise ValueError("supply conductivity and optional density with heat capacity")
    out = dict(k_W_mK=mix("k_W_mK",[f for _,f in parts]))
    if any("density_kg_m3" in materials[name] for name,_ in parts):
        if not all(0<materials[name].get("density_kg_m3",0)<float("inf") for name,_ in parts):
            raise ValueError("all constituents need positive density and heat capacity")
        masses = [materials[name]["density_kg_m3"]*f for name,f in parts]
        rho = fsum(masses)
        out.update(density_kg_m3=rho,cp_J_kgK=mix("cp_J_kgK",[m/rho for m in masses]))
    return out


def _halves(entries,background,materials,dz):
    """Return two axial paths and excess half-resistances over the faster half."""
    from csv import DictReader
    from io import StringIO
    from math import fsum
    conductivities = {}
    for side in (0,1):
        pieces = []
        for box,name in entries:
            i,a,b = box[2]
            low = i+side/2
            lo,hi = max(low,a),min(low+.5,b)
            if lo<hi:
                pieces.append(((*box[:2],(0,2*(lo-low),2*(hi-low))),name))
        paths = _columns_z(pieces,background)
        def inverse(name):
            rows = DictReader(StringIO(materials[name]["k_W_mK"]["csv_text"]))
            values = {float(r["k_W_mK"]) for r in rows}
            if len(values)!=1 or not 0<min(values)<float("inf"):
                raise ValueError("asymmetric mixed cells require constant constituent conductivity")
            return 1/values.pop()
        names = {name for _,path in paths for name,length in path}
        inv = {name:inverse(name) for name in names}
        k = fsum(area/fsum(length*inv[name] for name,length in path) for area,path in paths)
        conductivities[side] = (paths,k)
    fast = max(k for paths,k in conductivities.values())
    extra = tuple(dz/2*(1/k-1/fast) for paths,k in conductivities.values())
    return tuple(paths for paths,k in conductivities.values()),fast,extra


def _contacts(grid,corrections):
    nx,ny,nz = grid["shape"]
    stride = nx*ny
    added = {}
    for i,both in corrections.items():
        for side,r in zip((-1,1),both):
            if not r:
                continue
            j = i+side*stride
            if not 0<=j<nz*stride:
                face = "z-" if side<0 else "z+"
                if set(grid.get("faces",{}).get(face,{}))-{"flux_W_m2"}:
                    raise ValueError("resolve the asymmetric exterior half before applying surface cooling")
                continue
            key = min(i,j),max(i,j)
            added[key] = added.get(key,0.)+r
    contacts = []
    for i,j,r in grid.get("contacts",[]):
        if not 0<=r<float("inf"):
            raise ValueError("require finite nonnegative contact resistance")
        contacts.append([i,j,r+added.pop((min(i,j),max(i,j)),0.)])
    contacts.extend([i,j,r] for (i,j),r in sorted(added.items()))
    return contacts


def thermal_grid(grid,*,voxel_backing=None,support_layers,materials,layer_names,background,
                 finite_support=None,support_names=(),membrane=None,membrane_names=(),mix_cells=False,series_z=False,half_z=False):
    """Assign finite backing and remaining planar layers to Physics material tables."""
    from itertools import product
    from math import prod

    if (grid.get("frame")!="bench" or set(grid)&{"materials","k_W_mK","capacity_J_m3K"}
            or len(layer_names)!=len(support_layers) or set(materials)!=set(layer_names)|set(support_names)|set(membrane_names)|{background}
            or not all(isinstance(x,str) and x.strip() for x in materials)
            or any("nodes" in row for row in materials.values())):
        raise ValueError("use a bare bench grid, named layer and background tables without nodes")
    nx,ny,nz = grid["shape"]
    spacing = [x*1e9 for x in grid["spacing_m"]]
    origin = [x*1e9 for x in grid["origin_m"]]
    if (not all(type(x)==int and x>0 for x in grid["shape"]) or len(spacing)!=3 or len(origin)!=3
            or not all(map(isfinite,spacing+origin)) or min(spacing)<=0):
        raise ValueError("invalid bench grid")

    def span(axis,lo,hi):
        from math import floor,ceil
        def coordinate(x):
            t = (x-origin[axis])/spacing[axis]
            if abs(t-round(t))<=1e-9:
                t = round(t)
            elif not mix_cells:
                raise ValueError("align grid faces to backing edges and cover the full depth")
            if not 0<=t<=grid["shape"][axis]:
                raise ValueError("cover the full material region")
            return t
        a,b = coordinate(lo),coordinate(hi)
        return [(i,max(a,i),min(b,i+1)) for i in range(floor(a),ceil(b))] if b>a else []

    occupied = {}
    def assign(xs,ys,zs,name):
        for box in product(xs,ys,zs):
            x,y,z = (v[0] for v in box)
            entries = occupied.setdefault(x+nx*(y+ny*z),[])
            for other,_ in entries:
                if all(max(a,c)<min(b,d) for (_,a,b),(_,c,d) in zip(box,other)):
                    raise ValueError("front support and membrane overlap")
            entries.append((box,name))

    layers = 0
    if voxel_backing is not None:
        pitch = voxel_backing["pitch_nm"]
        layers = voxel_backing["layers"]
        if (type(layers)!=int or not 0<layers<len(layer_names) or not 0<pitch<float("inf")
                or len(voxel_backing["shape_xy"])!=2 or len(voxel_backing["origin_xy_nm"])!=2):
            raise ValueError("require a finite backing and remaining planar layers")
        extent = []
        for axis,(x,m) in enumerate(zip(voxel_backing["origin_xy_nm"],voxel_backing["shape_xy"])):
            if type(m)!=int or m<1:
                raise ValueError("invalid backing footprint")
            foot = span(axis,x-pitch/2,x+(m-.5)*pitch)
            if not foot:
                raise ValueError("resolve the backing footprint on the thermal grid")
            extent.append(foot)
    full = [[(i,i,i+1) for i in range(m)] for m in (nx,ny)]
    depth = 0.
    for j,(row,name) in enumerate(zip(support_layers,layer_names)):
        d = row["thickness_nm"]
        if (not 0<d<float("inf") or (j<layers and
                (round(d/pitch)<1 or abs(d/pitch-round(d/pitch))>1e-12))):
            raise ValueError("give positive layers and whole backing cubes")
        zs = span(2,-depth-d,-depth)
        if not zs:
            raise ValueError("resolve each layer on the thermal grid")
        xs,ys = extent if j<layers else full
        assign(xs,ys,zs,name)
        depth += d
    for model,names,key in ((finite_support,support_names,"material"),(membrane,membrane_names,"layer")):
        if model is None:
            if names:
                raise ValueError("supply the optical mask for each named region")
            continue
        p = model["pitch_nm"]
        if (not names or not model["line_indices"] or any(len(row)!=len(names) for row in model["line_indices"])
                or voxel_backing is not None and p!=pitch
                or finite_support is not None and p!=finite_support["pitch_nm"]):
            raise ValueError("give a common cube pitch and one name per optical material")
        if key=="material":
            sites = _support_sites(p,model["origin_nm"],model["material_ids"],len(names))
        else:
            if len(model["counts"])!=len(names):
                raise ValueError("supply a material name per membrane layer")
            sites = _film_sites(p,model["origin_xy_nm"],model["bottom_nm"],model["counts"])
        for site in sites:
            spans = [span(a,c-p/2,c+p/2) for a,c in enumerate(site["center_nm"])]
            if not all(spans):
                raise ValueError("resolve each front cube on the grid")
            assign(*spans,names[site[key]])
    if type(half_z)!=bool or half_z and not (series_z and mix_cells):
        raise ValueError("half_z requires mix_cells and series_z")
    corrections = {}
    groups = {}
    labels = {}
    for i in range(prod(grid["shape"])):
        fractions = {}
        for box,name in occupied.get(i,[]):
            fractions[name] = fractions.get(name,0.)+prod(b-a for _,a,b in box)
        remainder = 1-sum(fractions.values())
        if remainder>1e-14:
            fractions[background] = fractions.get(background,0.)+remainder
        parts = tuple(sorted(fractions.items()))
        if len(parts)==1:
            label = parts[0][0]
            if label not in groups:
                groups[label] = dict(materials[label],nodes=[])
        else:
            paths = _columns_z(occupied[i],background) if series_z else None
            halves = fast = None
            if half_z:
                halves,fast,corrections[i] = _halves(occupied[i],background,materials,grid["spacing_m"][2])
            signature = parts,paths,halves
            if signature not in labels:
                label = "mixed_"+str(len(labels))
                while label in materials or label in groups:
                    label += "_"
                labels[signature] = label
                groups[label] = dict(_blend(materials,parts,paths,fast),nodes=[])
                if half_z:
                    spec = groups[label]["k_W_mK"]
                    spec["source"] += f" half paths {halves}, link compensation m2 K/W {corrections[i]}"
            label = labels[signature]
        groups[label]["nodes"].append(i)
    if half_z:
        grid = dict(grid,contacts=_contacts(grid,corrections))
    return dict(grid,materials=groups)


def _film_sites(pitch_nm,origin_xy_nm,bottom_nm,counts):
    nx,ny = len(bottom_nm[0]),len(bottom_nm)
    x0,y0 = origin_xy_nm
    if (not nx or not counts or not 0<pitch_nm<float("inf") or not all(map(isfinite,(x0,y0)))
            or any(len(face)!=ny or any(len(row)!=nx for row in face)
                   for face in [bottom_nm,*counts])):
        raise ValueError("require matching rectangular membrane and spectral arrays")
    sites = []
    for y,row in enumerate(bottom_nm):
        for x,z in enumerate(row):
            if not isfinite(z) or z<0:
                raise ValueError("require nonnegative base height above support")
            for j,layer in enumerate(counts):
                n = layer[y][x]
                if type(n)!=int or n<0:
                    raise ValueError("supply nonnegative integer thickness in cubes")
                for i in range(n):
                    center = [x0+x*pitch_nm,y0+y*pitch_nm,z+(i+.5)*pitch_nm]
                    sites.append(dict(layer=j,xy=[x,y],center_nm=center))
                z += n*pitch_nm
    if not sites:
        raise ValueError("empty membrane")
    return sites


def _support_sites(pitch_nm,origin_nm,material_ids,count):
    x0,y0,z0 = origin_nm
    if (not 0<pitch_nm<float("inf") or not all(map(isfinite,origin_nm))
            or z0<pitch_nm/2 or not material_ids or not material_ids[0]
            or not material_ids[0][0]):
        raise ValueError("supply support centres in front, a 3-D mask and line indices")
    ny,nx = len(material_ids[0]),len(material_ids[0][0])
    sites = []
    for k,plane in enumerate(material_ids):
        if len(plane)!=ny or any(len(row)!=nx for row in plane):
            raise ValueError("non-rectangular support mask")
        for j,row in enumerate(plane):
            for i,m in enumerate(row):
                if type(m)!=int or not -1<=m<count:
                    raise ValueError("support index outside material list")
                if m>=0:
                    center = [x0+i*pitch_nm,y0+j*pitch_nm,z0+k*pitch_nm]
                    sites.append(dict(material=m,ijk=[i,j,k],center_nm=center))
    if not sites:
        raise ValueError("empty support")
    return sites
