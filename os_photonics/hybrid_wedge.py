"""Small-slope gap radiation and moving contact resistance during a thermal transient."""
import math

from .hybrid_facet import np, _quad


def openings(stop,moved):
    """Register dual cells and tangential displacement in the transverse bench plane."""
    from shapely.geometry import Polygon
    relief = []
    for state in stop["nodes"]:
        a,b = (np.asarray(moved[i]) for i in state["nodes"])
        slip = b[:2]-a[:2]
        state.update(slip_m=slip.tolist(),midplane_m=float((a[2]+b[2])/2))
        state["overlap_m2"] = 0.
        for poly in state["polygons_m"]:
            relief.append(dict(vertices_nm=(1e9*np.array(poly)).tolist(),
                               gap_nm=0. if state["closed"] else state["residual_gap_m"]*1e9))
    # Overlap both partitions, including a new neighbour after sliding.
    # A contact path requires both nodes to carry a closed state.
    left,right = _duals(stop,moved)
    for state in stop["nodes"]:
        state["overlap"] = []
    for i,p in left:
        state = stop["nodes"][i]
        for j,q in right:
            piece = Polygon(p).intersection(Polygon(q))
            if piece.area>0:
                other = stop["nodes"][j]
                state["overlap_m2"] += piece.area
                state["overlap"].append(dict(
                    polygon_m=[list(x) for x in piece.exterior.coords[:-1]],
                    opposite=other["nodes"][1],closed=state["closed"] and other["closed"],
                    z_m=float((moved[state["nodes"][0]][2]+moved[other["nodes"][1]][2])/2)))
    return relief


def _duals(stop,moved):
    faces = stop["triangles"]
    ids = {s["nodes"][0]:i for i,s in enumerate(stop["nodes"])}
    for side in (0,1):
        xy = {v:np.array(moved[stop["nodes"][i]["nodes"][side]][:2]) for v,i in ids.items()}
        cells = []
        for face in faces:
            for n,i in enumerate(face):
                a,b,c = (xy[face[(n+k)%3]] for k in range(3))
                cells.append((ids[i],[a,(a+b)/2,(a+b+c)/3,(a+c)/2]))
        yield cells


def roots(layer,scale,k,n):
    """Positive projected thickness ratio and its inverse in the H trace basis."""
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    mean = layer["length_nm"]
    metric = np.eye((2*n)**2)
    polygons = []
    for tile in layer["opening"]:
        depth = tile["gap_nm"]
        v = np.asarray(tile["vertices_nm"],float)
        if (v.shape!=(4,2) or not np.isfinite(v).all() or not 0<=depth<math.inf
                or k*layer["guide"]["n_clad"]*max(depth,mean)>=math.pi):
            raise ValueError("require finite quadrilaterals and sub-half-wave depths")
        poly = Polygon(v)
        if not poly.is_valid or not poly.exterior.is_ccw or not poly.equals(poly.convex_hull):
            raise ValueError("require convex counterclockwise tiles")
        polygons.append(poly)
        mesh = v[[0,1,3,2]].reshape(2,2,2)
        metric += (depth/mean-1)*_quad(n,mesh,0,0,scale)
    if not polygons or unary_union(polygons).area < (1-1e-12)*sum(p.area for p in polygons):
        raise ValueError("require nonoverlapping opening tiles")
    w,V = np.linalg.eigh(metric)
    if min(w)<=0:
        raise ValueError("unresolved thickness metric")
    def lift(power):
        return np.kron(np.eye(2),(V*w**power) @ V.T)
    return lift(.5),lift(-.5)


def network(*,grid,k_W_mK,stops,local_stops,faces):
    """Conductances between fixed heat capacities with moving series resistances."""
    from shapely.geometry import box, Polygon
    nx,ny,nz = grid["shape"]
    dx,dy,dz = pitch = grid["spacing_m"]
    x,y,z = grid["origin_m"]
    size = nx*ny*nz
    if isinstance(k_W_mK,(int,float)):
        k_W_mK = [k_W_mK]*size
    k = k_W_mK
    if len(k)!=size or any(not 0<v<math.inf for v in k) or len(stops)!=len(local_stops):
        raise ValueError("give positive conductivity per cell and matched thermal faces")
    volume = math.prod(pitch)
    links,exchanges,contacts = [],[],[]
    for spec,stop in zip(stops,local_stops):
        face = spec["face"]
        surface = z+face*dz
        if spec["layer"]!=stop["layer"]:
            raise ValueError("inconsistent stop order")
        pieces = []
        for node in stop["nodes"]:
            for pair in node["overlap"]:
                delta = pair["z_m"]-surface
                if abs(delta)>=dz/2:
                    raise ValueError("moving thermal face crossed a cell center")
                r = spec["closed_m2K_W"] if pair["closed"] else spec["open_m2K_W"]
                pieces.append((Polygon(pair["polygon_m"]),delta,r))
        for j in range(ny):
            for i in range(nx):
                a = i+nx*(j+ny*(face-1))
                b = a+nx*ny
                window = box(x+i*dx,y+j*dy,x+(i+1)*dx,y+(j+1)*dy)
                terms = []
                for poly,delta,r in pieces:
                    area = window.intersection(poly).area
                    if area:
                        resistance = (dz/2+delta)/k[a]+(dz/2-delta)/k[b]+r
                        terms.append([area,delta,r,area/resistance])
                rest = dx*dy-math.fsum(q[0] for q in terms)
                if rest < -1e-10*dx*dy:
                    raise ValueError("overlapping dual contact regions")
                g = max(0.,rest)/(dz/2*(1/k[a]+1/k[b])+spec["open_m2K_W"])
                links.append([a,b,g+math.fsum(q[3] for q in terms)])
                contacts.append(dict(pair=[a,b],pieces=terms,background_W_K=g))
    used = {a for a,b,g in links}
    if not faces or any(side not in ("x+","x-","y+","y-","z+","z-") or
                        set(spec)!={"temperature_K"} for side,spec in faces.items()):
        raise ValueError("provide prescribed thermal face temperatures")
    for a in range(size):
        for axis,h,count,stride in zip("xyz",pitch,grid["shape"],(1,nx,nx*ny)):
            pos = (a//stride)%count
            if pos<count-1 and not (axis=="z" and a in used):
                b = a+stride
                links.append([a,b,2*volume/h**2/(1/k[a]+1/k[b])])
            for sign,index in (("-",0),("+",count-1)):
                if pos==index and axis+sign in faces:
                    exchanges.append([a,2*volume*k[a]/h**2,faces[axis+sign]["temperature_K"]])
    return dict(links=links,convection=exchanges,contacts=contacts)


def solve(*,physics_source,initial_K,capacity_J_K,intervals,_snapshot=False,_adaptive=None,_reference=None,**case):
    """Use interval-start optics and exact linear heat evolution on each interval."""
    try:
        from os_physics import solve as evolve
        import scipy
        import shapely
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from . import hybrid_band,hybrid_heat,hybrid_local,port_receiver
    if not isinstance(physics_source,str) or not physics_source.strip() or (not intervals and not _snapshot):
        raise ValueError("identify the Physics revision and nonempty intervals")
    project = hybrid_local.partition(**case)
    cfg = project["settings"]
    shared = cfg["lead_mechanics"]["shared"]
    shared["wedge"] = True
    if (not cfg["follow_exit"] or set(cfg["thermal"])-{"k_W_mK","faces"}
            or any(cfg["materials"][s["layer"]][q]!=0
                   for s in shared["stops"] for q in ("dn_dK","dk_dK"))):
        raise ValueError("follow moving ports and use fixed transparent spacers")
    if set(cfg)-{"follow_exit","thermal","lead_mechanics","materials","target","heat_fraction",
                 "lead_materials","max_steps","tolerance_K"}:
        raise ValueError("unsupported transient settings")
    anchor = None
    if _reference is not None:
        original = hybrid_local.partition(**dict(case,band=_reference))
        anchor = hybrid_band.solve(**original["band"])
    cold = hybrid_band.solve(**project["band"],_cold=anchor)
    out = dict(status="incomplete",physics_source=physics_source,
               bench_offset_nm=project["bench_offset_nm"],steps=[])
    if anchor is not None:
        out.update(before_shift=anchor,after_shift=cold)
    report = cold
    T = initial_K
    t = 0.
    def sample():
        drive = dict(project["receiver"])
        if report is not cold and "reference_planes_nm" in report["tables"][0]:
            drive["reference_planes_nm"] = report["tables"][0]["reference_planes_nm"]
        return drive,hybrid_heat.assemble(report=report,target=cfg["target"],heat_fraction=cfg["heat_fraction"],
                                    keep_weights=True,clad_weights=True,include_leads=True,**drive)
    drive,mapping = sample()
    if mapping["status"]!="mapped":
        return dict(out,report=cold,mapping=mapping)
    pending = [(s,0) for s in reversed(intervals)]
    while True:
        interval,depth = pending.pop() if pending else (None,0)
        update = hybrid_heat.return_band(cold=cold,current=report,mapping=mapping,temperature_K=T,
                     materials=cfg["materials"],lead_materials=cfg["lead_materials"],
                     lead_mechanics=cfg["lead_mechanics"])
        report = update["report"]
        drive,mapping = sample()
        step = dict(time_s=t,temperature_K=T,returned=update,mapping=mapping)
        solid = update["shared_solid"]
        nodes = [v for stop in solid["stops"] for v in stop["nodes"]]
        step.update(max_slip_m=max((math.hypot(*v["slip_m"]) for v in nodes if "slip_m" in v),default=None),
                    max_contact_work_error_J=max((abs(v["compression_N"]*v["residual_gap_m"])
                                                 for v in nodes),default=0.),
                    net_contact_N=math.fsum(solid["contact_loads_z_N"]))
        out["steps"].append(step)
        step["drive"] = drive
        step["receiver"] = port_receiver.heat(report=report,heat_fraction=cfg["heat_fraction"],
                                              **drive)["receiver"]
        if mapping["status"]!="mapped":
            return out
        if interval is None:
            break
        dt = interval["duration_s"]
        if set(interval)!={"duration_s","faces"} or not 0<dt<math.inf:
            raise ValueError("provide a positive duration and face temperatures")
        links = network(grid=cfg["target"],k_W_mK=cfg["thermal"]["k_W_mK"],
                        local_stops=report["local_stops"],stops=shared["stops"],faces=interval["faces"])
        thermal = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                              times_s=[0,dt],power_W=mapping["covered_heat_W"],
                              capacity_J_K=capacity_J_K,links=links["links"],convection=links["convection"]))
        if _adaptive:
            rejected = []
            while True:
                change = max(abs(a-b) for a,b in zip(T,thermal["temperature_K"]))
                if change<=_adaptive[0]:
                    break
                rejected.append(dict(duration_s=dt,change_K=change))
                if depth>=_adaptive[1]:
                    return dict(out,status="unresolved_step",rejected=rejected)
                depth += 1
                dt /= 2
                pending.append((dict(interval,duration_s=dt),depth))
                thermal = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                                 times_s=[0,dt],power_W=mapping["covered_heat_W"],
                                 capacity_J_K=capacity_J_K,links=links["links"],convection=links["convection"]))
            step.update(duration_s=dt,change_K=change,rejected=rejected)
        step.update(network=links,thermal=thermal)
        t += dt
        T = thermal["temperature_K"]
    return dict(out,status="computed")


def example():
    from .hybrid_local import example as local
    case = local()
    case.pop("baths")
    cfg = case["settings"]
    del cfg["max_steps"],cfg["tolerance_K"]
    cfg["thermal"] = dict(k_W_mK=[1.]*12+[2.]*20+[1.]*12)
    case["band"]["source"] = "synthetic split guide, small slopes"
    case.update(initial_K=[330.]*44,capacity_J_K=[4.5e-15]*44,
                intervals=[dict(duration_s=t,faces={"z-":dict(temperature_K=300)}) for t in [2e-7,5e-7,4e-6]])
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
