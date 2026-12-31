"""Frictionless closure after prescribed transverse repositioning of clamped guides."""
import math
from copy import deepcopy
from itertools import combinations

from .hybrid_facet import np


class Unresolved(RuntimeError):
    pass


def overlay(body,left,right,a,b,tol):
    """Every extremum of a P1 gap occurs at a vertex of the common refinement."""
    from shapely.geometry import Polygon
    from shapely.geometry.polygon import orient
    xyz = np.asarray(body["nodes_m"])

    def surface(ids,z):
        faces = sorted({tuple(sorted(face)) for i in ids
                        for face in combinations(body["tetrahedra"][i],3)
                        if all(abs(xyz[j,2]-z)<=tol for j in face)})
        if not faces:
            raise ValueError("missing P1 slide surface")
        for face in faces:
            xy = xyz[list(face),:2]
            yield face,Polygon(xy),np.linalg.inv(np.c_[xy*1e9,np.ones(3)])

    points,rows,cells = [],[],[]
    upper = list(surface(right,b))
    for l,p,U in surface(left,a):
        for r,q,V in upper:
            tile = p.intersection(q)
            if not tile.area:
                continue
            indices = []
            for xy in list(orient(tile).exterior.coords)[:-1]:
                f = np.r_[np.asarray(xy)*1e9,1.]
                row = np.zeros(len(xyz))
                row[list(l)] = -(f @ U)
                row[list(r)] = f @ V
                j = next((i for i,x in enumerate(points) if math.dist(x,xy)<=tol),None)
                if j is None:
                    j = len(points)
                    points.append(xy)
                    rows.append(row)
                elif max(abs(rows[j]-row))>1e-8:
                    raise Unresolved("slide registration below tolerance")
                indices.append(j)
            for i in range(1,len(indices)-1):
                tri = [indices[0],indices[i],indices[i+1]]
                area = Polygon([points[j] for j in tri]).area
                if area>0:
                    cells.append((tri,area))
    return points,rows,cells


def dual(points,rows,cells,states,moved):
    """Use each refined vertex gap on its barycentric dual."""
    z = np.asarray(moved)[:,2]
    xy = np.asarray(points)
    for s,point,row in zip(states,points,rows):
        s.update(xy_m=list(point),normal_weights=row.tolist(),area_m2=0.,
                 polygons_m=[],overlap=[],midplane_m=float(abs(row)@z/2))
    for tri,area in cells:
        center = xy[tri].mean(axis=0)
        for i,j in enumerate(tri):
            a,b,c = xy[tri[i:]+tri[:i]]
            poly = np.array([a,(a+b)/2,center,(a+c)/2]).tolist()
            s = states[j]
            s["area_m2"] += area/3
            s["polygons_m"].append(poly)
            s["overlap"].append(dict(polygon_m=poly,z_m=s["midplane_m"],closed=s["closed"]))


def reaction(C,g,tol):
    """Solve a PSD contact dual, allowing redundant constraints at intersections."""
    from scipy.optimize import nnls
    if not len(g) or min(g)>=0:
        return np.zeros_like(g)
    length = max(abs(g))
    stiffness = np.max(np.diag(C))
    if stiffness<=0:
        raise Unresolved("rigid penetration")
    H,b = (C+C.T)/(2*stiffness),g/length
    values,vectors = np.linalg.eigh(H)
    keep = values>np.finfo(float).eps*len(g)*values[-1]
    U,d = vectors[:,keep],np.sqrt(values[keep])
    # Drop redundant directions only when the free gap has no component
    # there. Always audit the solution against the original full system.
    if np.max(abs(b-U@(U.T@b)))*length>tol:
        raise Unresolved("incompatible constrained gap")
    try:
        x,_ = nnls(d[:,None]*U.T,-(U.T@b)/d,maxiter=20*len(g))
    except RuntimeError as exc:
        raise Unresolved("normal contact iterations exhausted") from exc
    residual = length*(b+H@x)
    if min(residual)<-tol or np.any((x>0)&(abs(residual)>tol)):
        raise Unresolved("unresolved normal contact equilibrium")
    return x*length/stiffness


def load(ports,kc,spec):
    """Terminate antipodal radiation pairs with equal coherent H returns."""
    if "matrix" in spec:
        from .hybrid_track import vector_load
        return vector_load(ports,kc,**spec)
    if set(spec)!={"amplitude","distance_nm"}:
        raise ValueError("give [real,imag] H reflection and one-way distance_nm")
    r = complex(*spec["amplitude"])
    d = spec["distance_nm"]
    if not abs(r)<1 or not 0<=d<math.inf:
        raise ValueError("require passive partial reflection and nonnegative distance")
    rho = r*np.exp(2j*kc*d)
    y = (1-rho)/(1+rho)
    gram = (ports.conj().T@ports).real
    return (y-1)*gram,ports*(math.sqrt(1-abs(r)**2)/(1+rho))


def solve(*,offsets_nm,edge_returns,max_step_K,max_halvings,**case):
    """Offsets in bench axes, one per disconnected solid, ordered along +z."""
    from .hybrid_wedge import solve as transient
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    case = deepcopy(case)
    reference = deepcopy(case["band"])
    mount = case["settings"]["lead_mechanics"]["shared"]
    body = mount["solid"]
    groups = mount["groups"]
    band = case["band"]
    params = band["parameters"]
    guides = [params["left"],*[s["guide"] for s in params["layers"]],params["right"]]
    if (len(edge_returns)!=len(mount["stops"]) or len(offsets_nm)!=groups.count(None)+1
            or np.asarray(offsets_nm).shape!=(len(offsets_nm),2) or not np.isfinite(offsets_nm).all()
            or not 0<max_step_K<math.inf or type(max_halvings)!=int or max_halvings<0
            or not all(3*i+axis in body["fixed"] for i in range(len(body["nodes_m"])) for axis in (0,1))):
        raise ValueError("use transverse clamps, finite offsets, one return per stop and step limits")
    seen = {}
    block = 0
    for i,ids in enumerate(groups):
        if ids is None:
            block += 1
            continue
        offset = np.asarray(offsets_nm[block])
        guide = dict(guides[i],center_nm=(offset+guides[i].get("center_nm",[0,0])).tolist())
        if i==0 or i==len(groups)-1:
            side = "left" if not i else "right"
            if "guide" in band["exterior_leads"][side]:
                raise ValueError("sliding leads must follow their port")
            params[side] = guide
        else:
            params["layers"][i-1]["guide"] = guide
        for j in {v for t in ids for v in body["tetrahedra"][t]}:
            if seen.setdefault(j,block)!=block:
                raise ValueError("shared vertex between sliding solids")
    # Shift once, even when a bonded interface belongs to two sections.
    for j,index in seen.items():
        body["nodes_m"][j][:2] = (np.asarray(offsets_nm[index])*1e-9+body["nodes_m"][j][:2]).tolist()
    mount["slide"] = edge_returns
    try:
        result = transient(_reference=reference,_adaptive=(max_step_K,max_halvings),**case)
    except Unresolved as exc:
        result = dict(status="unresolved_contact",reason=str(exc))
    return dict(result,offsets_nm=offsets_nm,edge_returns=edge_returns)


def example():
    from .hybrid_wedge import example as cooling
    case = cooling()
    case.update(physics_source="OS Physics 8e7ba769ef5b6a571e0d300c05f2d1a668448eca",
                offsets_nm=[[0,0],[82,0],[-32,0]],max_step_K=12.,max_halvings=6,
                edge_returns=[dict(amplitude=[.35,.12],distance_nm=250),None])
    case["band"]["source"] = "synthetic shifted split guide"
    body = case["settings"]["lead_mechanics"]["shared"]["solid"]
    body["fixed"] = sorted(set(body["fixed"])|{i for i in range(108) if i%3!=2})
    case["settings"]["target"].update(origin_m=[-240e-9,-150e-9,-300e-9],
                                       spacing_m=[240e-9,150e-9,100e-9])
    case["intervals"] = [dict(case["intervals"][0],duration_s=12.5e-9)]
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
