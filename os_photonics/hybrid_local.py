"""Axially resolved leads, paired P1 stops and quasistatic bath continuation."""
from copy import deepcopy
from itertools import combinations
import math


def pairs(body,left,right,a,b,tol):
    """Match coincident linear triangles and their vertex degrees of freedom."""
    xyz = body["nodes_m"]
    def triangles(ids,h):
        return {tuple(sorted(face)) for j in ids for face in combinations(body["tetrahedra"][j],3)
                if all(abs(xyz[n][2]-h)<=tol for n in face)}
    lo,hi = triangles(left,a),triangles(right,b)
    upper = {n for face in hi for n in face}
    match = {}
    for i in sorted({n for face in lo for n in face}):
        found = [j for j in upper if math.dist(xyz[i][:2],xyz[j][:2])<=tol]
        if len(found)!=1:
            raise ValueError("require matching vertices across local contact")
        match[i] = found[0]
    if (not lo or len(set(match.values()))!=len(match)
            or {tuple(sorted(match[i] for i in t)) for t in lo}!=hi):
        raise ValueError("require matching P1 triangles across local contact")
    return match,sorted(lo)


def dual(match,triangles,moved,states):
    """Barycentric dual footprints in the mean displaced plane."""
    import numpy as np
    xy = {i:(np.array(moved[i][:2])+moved[j][:2])/2 for i,j in match.items()}
    by_node = dict(zip(match,states))
    for i,s in by_node.items():
        s.update(nodes=[i,match[i]],area_m2=0.,polygons_m=[])
    for face in triangles:
        center = sum(xy[i] for i in face)/3
        for n,i in enumerate(face):
            a,b,c = (xy[face[(n+k)%3]] for k in range(3))
            det = float(np.linalg.det([b-a,c-a]))
            if det<0:
                b,c = c,b
            s = by_node[i]
            s["area_m2"] += abs(det)/6
            s["polygons_m"].append(np.array([a,(a+b)/2,center,(a+c)/2]).tolist())
    for s in states:
        s["pressure_Pa"] = s["compression_N"]/s["area_m2"]


def thermal_links(grid,k,stops,report):
    """Parallel paths through closed dual cells and open background."""
    from .hybrid_contact import links
    from .hybrid_heat import axial_contacts
    nx,ny,nz = grid["shape"]
    conductivity = [k]*(nx*ny*nz) if isinstance(k,(float,int)) else k
    dz = grid["spacing_m"][2]
    patches = []
    for s,data in zip(stops,report.get("local_stops",[])):
        for node in data["nodes"]:
            if node["closed"]:
                patches.extend(dict(polygon_m=p,z_m=grid["origin_m"][2]+dz*s["face"],
                                    resistance_m2K_W=s["closed_m2K_W"]) for p in node["polygons_m"])
    return axial_contacts(grid,conductivity,patches,background=links(grid,stops,[]))


def partition(*,band,receiver,settings,axial_slices,lead_slices):
    """Promote all inner lead slices into the device, retaining exterior reference planes."""
    from .hybrid_contact import partition as split
    band,receiver,settings = deepcopy((band,receiver,settings))
    params = band["parameters"]
    layers = params["layers"]
    shared = settings["lead_mechanics"]["shared"]
    if set(lead_slices)!={"left","right"} or not shared.get("stops"):
        raise ValueError("require partitions for both leads and shared stops")
    start,end = band["exterior_planes_nm"]
    device = math.fsum(v["length_nm"] for v in layers)
    def lead(side,length):
        spec = band["exterior_leads"][side]
        return dict(spec,length_nm=length,guide=spec.get("guide",params[side]))
    params["layers"] = [lead("left",-start),*layers,lead("right",end-device)]
    for key in ("groups","laws"):
        shared[key] = [None,*shared[key],None]
    shared["stops"] = [dict(s,layer=s["layer"]+1,nodal=True) for s in shared["stops"]]
    body = shared["solid"]
    def shift(d):
        for node in body["nodes_m"]:
            node[2] += d*1e-9
        settings["target"]["origin_m"][2] += d*1e-9
    shift(-start)
    laws = settings["lead_materials"]
    settings["materials"] = [laws["left"],*settings["materials"],laws["right"]]
    counts = [lead_slices["left"],*axial_slices,lead_slices["right"]]
    model,config = split(band,settings,counts)
    refined = model["parameters"]["layers"]
    offset = start+refined[0]["length_nm"]
    shift(-refined[0]["length_nm"])
    model["parameters"]["layers"] = refined[1:-1]
    config["materials"] = config["materials"][1:-1]
    mount = config["lead_mechanics"]["shared"]
    for key in ("groups","laws"):
        mount[key] = mount[key][1:-1]
    mount["stops"] = [dict(s,layer=s["layer"]-1) for s in mount["stops"]]
    model["exterior_planes_nm"] = [start-offset,end-offset]
    receiver["reference_planes_nm"] = [z-offset for z in receiver["reference_planes_nm"]]
    return dict(band=model,settings=config,receiver=receiver,bench_offset_nm=offset)


def solve(*,physics_source,baths,**case):
    """Follow the previous converged optical and thermal contact state at each bath."""
    try:
        import os_physics
        import scipy
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from .hybrid_band import solve as spectrum
    from .hybrid_heat import steady
    from .port_receiver import heat
    if not isinstance(physics_source,str) or not physics_source.strip() or not baths:
        raise ValueError("identify the Physics revision and provide bath faces")
    project = partition(**case)
    cold = spectrum(**project["band"])
    settings = project["settings"]
    receiver = project["receiver"]
    steps = []
    previous = cold
    for faces in baths:
        drive = dict(receiver)
        if steps:
            drive["reference_planes_nm"] = previous["tables"][0]["reference_planes_nm"]
        active = dict(settings,thermal=dict(settings["thermal"],faces=faces))
        step = steady(cold=cold,_initial=previous,**active,**drive)
        steps.append(dict(step,faces=faces))
        if step["status"]!="converged":
            break
        previous = step["returned"]["report"]
        drive.update(reference_planes_nm=previous["tables"][0]["reference_planes_nm"])
        steps[-1].update(output_drive=drive,output_power=heat(report=previous,
                         heat_fraction=settings["heat_fraction"],**drive))
    return dict(status=steps[-1]["status"],physics_source=physics_source,steps=steps,
                bench_offset_nm=project["bench_offset_nm"])


def example():
    """Synthetic eccentric end loading on a split guide."""
    from .hybrid_contact import example as mean
    case = mean()
    case.update(physics_source="OS Physics e236c129423040cae739fb71af23bc9a31306a8c",
                baths=[{"z-":dict(temperature_K=t)} for t in (330,324,300)],
                lead_slices=dict(left=2,right=2))
    case["band"]["source"] = "synthetic paired nodal stops"
    settings = case["settings"]
    settings["target"].update(shape=[2,2,11],spacing_m=[150e-9,150e-9,100e-9])
    shared = settings["lead_mechanics"]["shared"]
    body = shared["solid"]
    base = body["nodes_m"][:4]
    levels = [-250,-125,0,.35,249.95,499.55,500,625,750]
    body["nodes_m"] = [[x,y,z*1e-9] for z in levels for x,y,_ in base]
    body["tetrahedra"] = [[n+4*i for n in cell] for i in (0,1,3,4,6,7)
                          for cell in body["tetrahedra"][:6]]
    body["material_ids"] = [0]*36
    body["fixed"] = [i for i in range(108) if i//12 in (0,4,8) or i%3!=2 and i//12!=2]
    body["loads_N"] = [[0.,0.,0.] for _ in body["nodes_m"]]
    body["loads_N"][8] = [1e-7,0.,-6e-7]
    shared["groups"] = [list(range(12)),None,list(range(12,24)),None,list(range(24,36))]
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
