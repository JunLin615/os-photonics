"""Continuous piecewise-linear axial sweeps of bilinear guide sections."""
from .open_facet import np


def cascade(modes,layers,scale,k,n,sector,incident):
    """First Magnus term per axial cell, in the common Hermite basis."""
    from .hybrid_facet import _cascade, _quad
    expanded = []
    ranges = []
    for layer in layers:
        start = len(expanded)
        if "faces_nm" not in layer:
            expanded.append(layer)
        else:
            faces = np.asarray(layer["faces_nm"],dtype=float)
            nx,ny,nz = layer["shape"]
            px,py = layer.get("padding",[0,0])
            for lo,hi in zip(faces,faces[1:]):
                # The eliminated Maxwell operator and the Joule form are
                # both linear in these overlap matrices at fixed material.
                mid = (lo+hi)/2
                step = (hi-lo)/(2*np.sqrt(3))
                blocks = {(i,j):(_quad(n,mid-step,i,j,scale)+_quad(n,mid+step,i,j,scale))/2
                          for j in range(ny+2*py) for i in range(nx+2*px)}
                expanded.append(dict(layer,shape=[nx,ny,1],length_nm=layer["length_nm"]/nz,
                                     _blocks=blocks))
        ranges.append(slice(start,len(expanded)))
    left,right,loss,volumes = _cascade(modes,expanded,scale,k,n,sector,incident)
    merged = []
    for layer,span in zip(layers,ranges):
        group = volumes[span]
        if "faces_nm" not in layer:
            merged.append(group[0])
            continue
        tail = sum(np.asarray(v["outside"]) for v in group)
        merged.append(dict(group[0],shape=[*group[0]["shape"][:2],len(group)],
                           regions=[r for v in group for r in v["regions"]],
                           absorption=[m for v in group for m in v["absorption"]],
                           outside=tail.tolist(),faces_nm=layer["faces_nm"]))
    return left,right,[sum(loss[s]) for s in ranges],merged


def transfer(section,target,columns):
    """Integrate moving footprints across each overlapping thermal z interval."""
    from .hybrid_heat import _rotated
    from .port_receiver import _areas
    src = section["grid"]
    nx,ny,nz = src["shape"]
    tx,ty,tz = target["shape"]
    count = nx*ny
    faces = np.asarray(src["faces_m"])
    volumes = np.asarray(src["cell_volume_m3"]).reshape(nz,count)
    density = np.asarray(section["heat_W"]).reshape(nz,count)/volumes
    dz = src["spacing_m"][2]
    hz = target["spacing_m"][2]
    z0 = src["origin_m"][2]-target["origin_m"][2]
    heat,core = np.zeros((2,tz,ty*tx))
    flat = dict(target,shape=[tx,ty,1])
    # Check extrema even where no integration node would detect a small overhang.
    pitch = np.asarray(target["spacing_m"][:2])
    xy = (faces-target["origin_m"][:2])/pitch
    complete = bool(np.all(xy>=-1e-12) and np.all(xy<=[tx+1e-12,ty+1e-12])
                    and z0>=-1e-12*dz and z0+nz*dz<=tz*hz+1e-12*dz)
    nodes,weights = np.polynomial.legendre.leggauss(6)
    totals = volumes.sum(axis=0)
    if columns is not None:
        weights_by_cell = [{} for _ in range(count)]
    for j,(lo,hi) in enumerate(zip(faces,faces[1:])):
        start = z0+j*dz
        regions = section["regions"][j*count:(j+1)*count]
        for k in range(tz):
            a,b = max(0.,k*hz-start),min(dz,(k+1)*hz-start)
            if b<=a:
                continue
            for node,w in zip(nodes,weights):
                mesh = lo+(hi-lo)*((a+b+node*(b-a))/(2*dz))
                length = w*(b-a)/2
                dv = np.asarray(list(_areas(mesh,nx,ny)))*length
                grid = dict(src,shape=[nx,ny,1],vertices_m=mesh,cell_volume_m3=dv,
                            spacing_m=[*src["spacing_m"][:2],length])
                piece = dict(grid=grid,regions=regions,heat_W=density[j]*dv)
                local = [] if columns is not None else None
                power,volume,inside = _rotated(piece,flat,np.ones((1,1)),local)
                complete = complete and inside
                heat[k] += power
                core[k] += volume
                if columns is not None:
                    for i,entries in enumerate(local):
                        row = weights_by_cell[i]
                        for index,f in entries:
                            key = k*tx*ty+index
                            row[key] = row.get(key,0.)+float(f*dv[i]/totals[i])
    if columns is not None:
        columns.extend([[index,value] for index,value in row.items()] for row in weights_by_cell)
    return heat.ravel(),core.ravel(),complete


def relief(*, layer, entrance_nm, exit_nm, snap_nm=None):
    """Partition column end heights into ordinary masked sections, in increasing z."""
    import math
    from copy import deepcopy
    from .hybrid_mechanics import _array
    if np is None:
        return dict(status="missing_dependency",package="numpy")

    if (set(layer)-{"guide","shape","length_nm","k_core","k_clad","nodes","padding","core_mask"}
            or len(layer["shape"])!=3 or any(type(n) is not int or n<1 for n in layer["shape"])):
        raise ValueError("require a sampled rectangular section without column overrides")
    nx,ny,_ = layer["shape"]
    mask = np.asarray(layer.get("core_mask",np.ones((ny,nx),bool)))
    if mask.shape!=(ny,nx) or mask.dtype.kind!="b" or not mask.any():
        raise ValueError("supply a nonempty boolean core_mask")
    bounds = _array([entrance_nm,exit_nm],(2,ny,nx))
    if snap_nm is not None:
        if type(snap_nm) not in (float,int) or not math.isfinite(snap_nm) or snap_nm<=0:
            raise ValueError("require positive finite snap_nm")
        bounds = np.rint(bounds/snap_nm)*snap_nm
    lower,upper = bounds
    if not np.isfinite(bounds).all() or np.any(lower[mask]>=upper[mask]):
        raise ValueError("require positive column lengths after snapping")
    edges = np.unique(bounds[:,mask])
    layers = []
    for a,b in zip(edges,edges[1:]):
        active = mask & (lower<=a) & (upper>=b)
        if not active.any():
            raise ValueError("separate disconnected axial spans with explicit spacer sections")
        layers.append(dict(deepcopy(layer),length_nm=float(b-a),core_mask=active.tolist()))
    return dict(layers=layers,planes_nm=edges.tolist(),entrance_nm=lower.tolist(),exit_nm=upper.tolist())
