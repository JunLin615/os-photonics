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
