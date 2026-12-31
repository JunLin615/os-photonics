"""One bonded linear solid spanning both finite leads and the optical stack."""
from itertools import combinations
import math

from .hybrid_facet import np


def _cuts(body, result, groups):
    """Separate element contributions to the assembled residual on shared faces."""
    xyz = np.asarray(body["nodes_m"])
    cells = body["tetrahedra"]
    prior = None
    cuts = []
    for i,ids in enumerate(groups):
        if ids is None:
            prior = None
            continue
        force = {}
        for j in ids:
            cell = cells[j]
            xx,yy,zz,xy,yz,zx = result["stress_Pa"][j]
            stress = np.array([[xx,xy,zx],[xy,yy,yz],[zx,yz,zz]])
            dx = xyz[cell[1:]]-xyz[cell[0]]
            gradients = np.linalg.inv(dx).T
            gradients = np.vstack((-gradients.sum(axis=0),gradients))
            element = abs(np.linalg.det(dx))/6 * gradients @ stress
            for node,value in zip(cell,element):
                force[node] = force.get(node,0)+value
        if prior is not None:
            shared = sorted(prior.keys() & force.keys())
            def triangles(indices):
                return {face for k in indices for face in combinations(sorted(cells[k]),3)
                        if all(node in shared for node in face)}
            faces = triangles(ids)
            if (not faces or faces!=triangles(groups[i-1]) or
                    set(shared)!={n for face in faces for n in face}):
                raise ValueError("require conforming bonded triangles between adjacent sections")
            left = np.array([prior[n] for n in shared])
            right = np.array([force[n] for n in shared])
            cuts.append(dict(after=i-1,nodes=shared,triangles=sorted(faces),
                             left_N=left.sum(axis=0).tolist(),right_N=right.sum(axis=0).tolist(),
                             joint_load_N=(left+right).sum(axis=0).tolist(),
                             left_nodal_N=left.tolist(),right_nodal_N=right.tolist()))
        prior = force
    return cuts


def constrained(request,cold,grid,temperatures,shared):
    """Read hot dimensions, tensor laws and port locations from one reference mesh."""
    from .hybrid_solid import _thermal_solid, _project
    from .hybrid_band import solve

    params = request["parameters"]
    leads = request["exterior_leads"]
    if (set(leads)!={"left","right"} or params["polarization"]!="both"
            or not request["save_traces"] or not request["retain"] or not request["subspaces"]):
        raise ValueError("require two mapped leads, both sectors, save_traces, retain and subspaces")
    if (not isinstance(shared,dict) or set(shared)-{"zero_shear_below","stops","wedge","slide","block_z_m","lead_delta_n"}!=
            {"solid","stress_free_K","groups","laws","tolerance_m","strain_kind","follow_port"}
            or type(shared["follow_port"]) is not bool):
        raise ValueError("supply one shared solid, section groups, laws and boolean follow_port")
    options = dict(shared)
    wedge = options.pop("wedge",False)
    if type(wedge) is not bool or (wedge and not all(
            s.get("nodal") for s in shared.get("stops") or [{}])):
        raise ValueError("wedge requires paired nodal stops")
    slide = options.pop("slide",None)
    if slide is not None and (not wedge or len(slide)!=len(shared["stops"])):
        raise ValueError("slide requires wedge returns")
    block_z = options.pop("block_z_m",None)
    tuning = options.pop("lead_delta_n",None)
    if (block_z is not None or tuning is not None) and slide is None:
        raise ValueError("moving clamps or switched leads require sliding blocks")
    follow = options.pop("follow_port")
    solid = options.pop("solid")
    tol = options["tolerance_m"]
    reference = options.pop("stress_free_K")
    start,end = request["exterior_planes_nm"]
    layers = params["layers"]
    device = math.fsum(t["length_nm"] for t in layers)
    stack = [dict(leads["left"],length_nm=-start),*layers,dict(leads["right"],length_nm=end-device)]
    for side in leads:
        if follow and cold["tables"][0]["exterior_leads"][side].get("guide",params[side])!=params[side]:
            raise ValueError("following port must match its cold lead")
    if any({"photoelastic","vertices_nm","faces_nm","core_mask"} & set(t)
           or "epsilon_lossless" in t["guide"] for t in stack):
        raise ValueError("shared solid requires unstrained rectangular sections")
    laws = options.pop("laws")
    if len(laws)!=len(stack) or any(("continuous_orders" in t)!=(law is None)
                                    for t,law in zip(stack,laws)):
        raise ValueError("one photoelastic law per guided section and null per transparent gap")
    groups = options.pop("groups")
    if len(groups)!=len(stack):
        raise ValueError("give a tetrahedron group for every bonded section")
    stops = options.pop("stops",None)
    closed = []
    evidence = {}
    if stops is None:
        body,result,nodal,_ = _thermal_solid(grid,temperatures,solid,reference,None,tol)
    else:
        from .hybrid_contact import contact
        body,result,nodal,evidence = contact(grid,temperatures,solid,reference,tol,stack,groups,start,stops,slide is not None,block_z)
        closed = [s["layer"] for s in evidence["stops"] if s["closed"]]
    fit = dict(fields=[],sections=[],**options)
    planes = [start]
    shifts = [None]*(len(stack)+1)
    used = set()
    for i,(layer,ids,law) in enumerate(zip(stack,groups,laws)):
        planes.append(planes[-1]+layer["length_nm"])
        if ids is None:
            if law is not None or groups[i-1] is None:
                raise ValueError("only isolated transparent gaps may omit a solid group")
            fit["fields"].append(None)
            fit["sections"].append(None)
            continue
        if used.intersection(ids):
            raise ValueError("require disjoint solid groups")
        used.update(ids)
        # _project uses the coefficient table only to label the result.
        piece = _project(band=dict(parameters=dict(layers=[layer])),solid=body,result=result,
                         flat_faces=False,origin_m=planes[i]*1e-9,groups=[ids],
                         laws=[law if law is not None else laws[0]],**options)
        section = piece["sections"][0]
        fit["sections"].append(section)
        fit["fields"].append(piece["fields"][0])
        face = np.asarray(section["face_m"])
        if shifts[i] is not None and abs(face[2,0]-shifts[i])>tol:
            raise ValueError("incompatible mean motion across bonded faces")
        shifts[i:i+2] = face[2].tolist()
        guide = layer["guide"] = dict(layer["guide"])
        guide["core_nm"] = (guide["core_nm"]+1e9*(face[:2,1]-face[:2,0])).tolist()
        theta = guide.get("angle_rad",0)
        c,s = math.cos(theta),math.sin(theta)
        delta = np.array([[c,-s],[s,c]]) @ face[:2].mean(axis=1)
        guide["center_nm"] = (guide.get("center_nm",[0,0])+1e9*delta).tolist()
        if law is None:
            section.pop("photoelastic")
        else:
            layer["photoelastic"] = section["photoelastic"]
    cuts = _cuts(body,result,groups)
    hot = np.asarray(planes)+np.array(shifts)*1e9
    if slide is not None:
        for stop in evidence["stops"]:
            i = stop["layer"]
            area = math.fsum(v["area_m2"] for v in stop["nodes"])
            stop["overlap_m2"] = area
            if area:
                # Use common-footprint mean instead of averaging unsupported overhang.
                width = math.fsum(v["area_m2"]*max(0.,v["residual_gap_m"])
                                  for v in stop["nodes"])/area
                center = hot[i+1:i+3].mean()
                hot[i+1:i+3] = [center-5e8*width,center+5e8*width]
            elif hot[i+2]<=hot[i+1]:
                from .hybrid_slide import Unresolved
                raise Unresolved("detached projections cross in z")
    for i in closed:
        hot[i+1:i+3] = hot[i+1:i+3].mean()
    if any(d<=0 and i-1 not in closed for i,d in enumerate(np.diff(hot))):
        raise ValueError("shared solid closes or reverses a section")
    for layer,length in zip(stack,np.diff(hot)):
        layer["length_nm"] = float(length)
    for side,layer in (("left",stack[0]),("right",stack[-1])):
        layer.pop("length_nm")
        leads[side] = layer
        if tuning is not None:
            if not follow or set(tuning)!={"left","right"} or not math.isfinite(tuning[side]):
                raise ValueError("finite core index tuning on both following exterior leads")
            layer["guide"]["n_core"] += tuning[side]
        if follow:
            params[side] = dict(layer["guide"])
    origin = float(hot[1])
    request["exterior_planes_nm"] = [float(hot[0]-origin),float(hot[-1]-origin)]
    if stops is not None:
        params["layers"] = [v for i,v in enumerate(layers) if i not in closed]
        if not params["layers"]:
            raise ValueError("keep at least one finite guided layer between leads")
    if wedge:
        from .hybrid_wedge import openings
        for j,stop in enumerate(evidence["stops"]):
            if slide is None:
                relief = openings(stop, result["deformed_m"])
            else:
                relief = [dict(vertices_nm=(np.asarray(poly)*1e9).tolist(),
                               gap_nm=max(0.,v["residual_gap_m"]*1e9))
                          for v in stop["nodes"] for poly in v["polygons_m"]]
            if not stop["closed"]:
                layer = layers[stop["layer"]]
                if relief:
                    layer["opening"] = relief
                if slide is not None and slide[j] is not None:
                    layer["edge_return"] = slide[j]
    report = solve(**request,_cold=cold)
    if stops is not None:
        if stops[0].get("nodal"):
            report["local_stops"] = evidence["stops"]
        report["closed_layers"] = closed
        report["tables"][0]["cold_layer_indices"] = [i for i in range(len(layers)) if i not in closed]
    # S and drive planes are local to the hot entrance. Volumes use bench z.
    report["tables"][0]["bench_origin_nm"] = origin
    for row in report["samples"]:
        for v in [*row.get("volumes",[]),*row.get("lead_volumes",{}).values()]:
            v["origin_nm"][2] += origin
    return dict(report=report,shared_solid=dict(solid=body,mechanical=result,nodal_K=nodal.tolist(),
                projection=fit,groups=groups,cuts=cuts,cold_planes_nm=planes,bench_planes_nm=hot.tolist(),
                follow_port=follow,**evidence))


def example():
    """Synthetic bonded stack with two transparent, compliant spacers."""
    from .hybrid_leads import example as mounted
    case = mounted()
    case["physics_source"] = "OS Physics 01b02deef90787d61f1353d2ce31da213c6e9fa1"
    case["band"]["source"] = "synthetic bonded leads and transparent spacers"
    settings = case["settings"]
    mount = settings.pop("lead_mechanics")["left"]
    solid = mount["solid"]
    base = solid["nodes_m"][:4]
    solid["nodes_m"] = [[x,y,z*1e-9] for z in (-250,0,80,580,700,950) for x,y,_ in base]
    solid["tetrahedra"] = [[n+4*i for n in cell] for i in range(5) for cell in solid["tetrahedra"]]
    solid["fixed"] = [i for i in range(72) if i%3!=2 or i<12 or i>=60]
    solid["materials"].append(dict(E_Pa=25e9,nu=.25,alpha_per_K=5e-5))
    solid["material_ids"] = [i%2 for i in range(5) for _ in range(6)]
    mount["groups"] = [list(range(i*6,i*6+6)) for i in range(5)]
    law = mount["laws"][0]
    mount["laws"] = [law,None,law,None,law]
    settings["lead_mechanics"] = dict(shared=mount)
    return case
