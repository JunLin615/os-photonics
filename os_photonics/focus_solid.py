"""Sample linear bench tetrahedra over focused patch reference cubes."""
from math import isfinite

from .cubepolar import build
from .guide_overlap import intersect, np


def project(packet, solid, result, origin_m, axes_bench, tolerance_m, source):
    """Return a JSON-ready displacement field without requiring Physics."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (packet.get("kind")!="focused_patch" or "displacement_field" in packet["patch"]
            or any(r.get("kind")!="solid" or r.get("frame")!="bench" for r in (solid,result))
            or solid.get("order",1)!=1 or not isfinite(tolerance_m) or tolerance_m<0
            or not isinstance(source,str) or not source.strip()):
        raise ValueError("expected reference focused packet, linear bench solid and provenance")

    reference = None
    for row in packet["rows"]:
        if row["status"]!="computed":
            return dict(status="optical_unresolved")
        geometry = [(s["ijk"],s["center_nm"]) for s in row["local"]["sites"]]
        if reference is None:
            reference = geometry
        if reference!=geometry:
            raise ValueError("require common occupied lattice across wavelengths")
    pitch = packet["rows"][0]["local"]["pitch_nm"]*1e-9
    return _project(reference,pitch,solid,result,origin_m,axes_bench,tolerance_m,source)


def _project(reference,pitch,solid,result,origin_m,axes_bench,tolerance_m,source):
    if (any(r.get("kind")!="solid" or r.get("frame")!="bench" for r in (solid,result))
            or solid.get("order",1)!=1):
        raise ValueError("expected linear bench solid")
    def finite(value,shape):
        a = np.asarray(value,dtype=float)
        if a.shape!=shape or not np.isfinite(a).all():
            raise ValueError("invalid registration or solid arrays")
        return a

    axes = finite(axes_bench,(3,3)).T
    origin = finite(origin_m,(3,))
    if np.linalg.det(axes)<=0 or np.linalg.norm(axes.T@axes-np.eye(3))>1e-10:
        raise ValueError("expected right handed orthonormal axes")
    shape = (len(solid["nodes_m"]),3)
    xyz = finite(solid["nodes_m"],shape)
    motion = finite(result["displacement_m"],shape)
    if not np.allclose(xyz+motion,finite(result["deformed_m"],shape),rtol=0,atol=tolerance_m):
        raise ValueError("solid displacement does not match nodes")
    cells = solid["tetrahedra"]
    if not cells or any(len(c)!=4 or any(type(i) is not int or not 0<=i<len(xyz) for i in c)
                        for c in cells):
        raise ValueError("invalid linear tetrahedra")
    sites,trace = [],[]
    spans = np.full(3,pitch)
    points = (xyz-origin)@axes
    for ijk,center in reference:
        local = points-np.array(center)*1e-9
        total = 0.
        shift = np.zeros(3)
        terms = []
        for i,c in enumerate(cells):
            part = intersect(local[c],motion[c],spans,axes,mean_motion=True)
            if part is None:
                continue
            # Linear tetrahedral displacement, integrated over the clipped volume.
            volume,mean = part
            total += volume
            shift += volume*mean
            terms.append([i,float(volume/pitch**3)])
        if abs(total/pitch**3-1)>1e-8:
            raise ValueError("incomplete or multiply covered optical cube")
        sites.append(dict(ijk=ijk,delta_nm=(1e9*shift/total).tolist()))
        trace.append(dict(ijk=ijk,volume_fractions=terms))
    return dict(status="mapped",displacement_field=dict(source=source,sites=sites),
                trace=trace,origin_m=origin_m,axes_bench=axes_bench,tolerance_m=tolerance_m)


def return_focus(packet, **inputs):
    """Recompute the translated dipole lattice, retaining its thermal registration."""
    projection = project(packet,**inputs)
    if projection["status"]!="mapped":
        return projection
    case = dict(packet["patch"],displacement_field=projection["displacement_field"])
    spec = (dict(focus_lines=packet["focus_lines"]) if "focus_lines" in packet else
            dict(wavelengths_nm=[r["wavelength_nm"] for r in packet["rows"]]))
    hot = build(case,**spec)
    if "surface" in packet:
        hot["surface"] = packet["surface"]
    hot["solid_projection"] = projection
    return hot


def thermal(packet, optical, grid, temperature_K, reference_K, solid, tolerance_m, source):
    """Interpolate cell temperatures at linear solid nodes with constant edge extension."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    body,result,nodal = _thermal(grid,temperature_K,reference_K,solid,tolerance_m)
    projection = project(packet,body,result,optical["origin_m"],optical["axes_bench"],tolerance_m,source)
    return dict(projection,solid=body,result=result,nodal_K=nodal.tolist())


def cubes(case, grid, temperature_K, reference_K, solid, tolerance_m, source):
    """Project onto arbitrary reference dipoles in the common optical/bench frame."""
    body,result,nodal = _thermal(grid,temperature_K,reference_K,solid,tolerance_m)
    geometry = [(i,c["center_nm"]) for i,c in enumerate(case["cells"])]
    report = _project(geometry,case["pitch_nm"]*1e-9,body,result,[0.]*3,
                      np.eye(3).tolist(),tolerance_m,source)
    return dict(report,solid=body,result=result,nodal_K=nodal.tolist())


def _thermal(grid,temperature_K,reference_K,solid,tolerance_m):
    from os_physics import solve
    from itertools import product
    if (grid.get("frame")!="bench" or "delta_K" in solid or "cell_mean_K" in solid
            or not isfinite(reference_K) or reference_K<=0 or not isfinite(tolerance_m) or tolerance_m<0):
        raise ValueError("provide bench grid, reference temperature and an unheated solid")
    shape = np.array(grid["shape"])
    values = np.asarray(temperature_K,float).reshape(tuple(shape),order="F")
    pitch = np.array(grid["spacing_m"])
    xyz = np.array(solid["nodes_m"])-grid["origin_m"]
    if not np.isfinite(values).all() or (values<=0).any() or not np.isfinite(xyz).all():
        raise ValueError("invalid temperatures or vertices")
    if np.any(xyz < -tolerance_m) or np.any(xyz > pitch*shape+tolerance_m):
        raise ValueError("solid outside thermal grid")
    fractional = np.clip(xyz/pitch-.5,0,shape-1)
    base = fractional.astype(int)
    part = fractional-base
    nodal = np.zeros(len(base))
    for corner in product((0,1),repeat=3):
        ids = np.minimum(base+corner,shape-1)
        nodal += np.prod(np.where(corner,part,1-part),axis=1)*values[tuple(ids.T)]
    body = dict(solid,delta_K=(nodal-reference_K).tolist())
    result = solve(body)
    return body,result,nodal
