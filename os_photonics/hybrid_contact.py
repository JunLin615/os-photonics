"""Frictionless mean-face stops on a shared P1 guide assembly."""
from itertools import combinations
import math

from .hybrid_facet import np


def partition(band, settings, counts):
    """Split guided layers on existing shared tetrahedron faces."""
    from .hybrid_solid import slices
    shared = settings["lead_mechanics"]["shared"]
    layers = band["parameters"]["layers"]
    body = shared["solid"]
    tol = shared["tolerance_m"]
    split = slices(band=band,mechanics={},counts=counts,materials=settings["materials"])
    refined = split["band"]["parameters"]["layers"]
    ids = shared["groups"]
    laws = shared["laws"]
    if (len(ids)!=len(layers)+2 or len(laws)!=len(ids) or
            any(settings.get(k) is not None for k in
                ["mechanics","finite_clad","section_k_W_mK","contact_patches"])):
        raise ValueError("shared slices require one group per section and fixed thermal properties")
    groups,fields,indices = [ids[0]],[laws[0]],{}
    z = np.asarray(body["nodes_m"])[:,2]
    start = 0.
    for i,(layer,count) in enumerate(zip(layers,counts)):
        n = count if type(count) is int else 1+len(count["cuts_nm"])
        if "continuous_orders" in layer and n!=1:
            raise ValueError("do not split transparent gaps")
        indices[i] = len(groups)-1
        for _ in range(n):
            end = start+refined[len(groups)-1]["length_nm"]*1e-9
            group = ids[i+1]
            if group is not None:
                group = [j for j in group if min(z[body["tetrahedra"][j]])>=start-tol
                         and max(z[body["tetrahedra"][j]])<=end+tol]
                if not group:
                    raise ValueError("axial slice requires matching tetrahedral faces")
            groups.append(group)
            fields.append(laws[i+1])
            start = end
        if ids[i+1] is not None and sorted(j for g in groups[-n:] for j in g)!=sorted(ids[i+1]):
            raise ValueError("axial partition cuts solid elements")
    model = dict(shared,groups=groups+[ids[-1]],laws=fields+[laws[-1]])
    if "stops" in shared:
        model["stops"] = [dict(s,layer=indices[s["layer"]]) for s in shared["stops"]]
    return split["band"],dict(settings,materials=split["materials"],lead_mechanics=dict(shared=model))


def links(grid, stops, closed):
    """Full-face areal resistance on fixed, distinct thermal interfaces."""
    nx,ny,nz = grid["shape"]
    rows = []
    prior = 0
    index = -1
    for s in stops:
        if ("nodal" in s and s["nodal"] is not True) or set(s)-{"nodal"}!={"layer","face","open_m2K_W","closed_m2K_W"}:
            raise ValueError("give cold gap layer, thermal face and both resistances")
        i,f = s["layer"],s["face"]
        if (type(i) is not int or type(f) is not int or not index<i or not prior<f<nz
                or any(type(r) not in (int,float) or not 0<=r<math.inf
                       for r in (s["open_m2K_W"],s["closed_m2K_W"]))):
            raise ValueError("give increasing gap and face indices and nonnegative resistances")
        prior,index = f,i
        r = s["closed_m2K_W"] if i in closed else s["open_m2K_W"]
        rows.extend([j,j+nx*ny,r] for j in range((f-1)*nx*ny,f*nx*ny))
    return rows


def _weights(body, ids, h, tol):
    xyz = np.asarray(body["nodes_m"])
    weights = np.zeros(len(xyz))
    for j in ids:
        for face in combinations(body["tetrahedra"][j],3):
            a,b,c = xyz[list(face)]
            if max(abs(p[2]-h) for p in (a,b,c))<=tol:
                weights[list(face)] += np.linalg.norm(np.cross(b-a,c-a))/6
    if not weights.sum():
        raise ValueError("missing axial contact face")
    return weights/weights.sum()


def contact(grid, temperatures, solid, reference, tol, stack, groups, start, stops,slide=False,block_z_m=None):
    """Condense independent linear solid solves to a unilateral compliance problem."""
    from os_physics import solve
    from scipy.optimize import nnls
    from .hybrid_solid import _thermal_solid
    if not stops or solid.get("stops") or solid.get("order",1)!=1:
        raise ValueError("require mean stops and a linear P1 assembly")
    links(grid,stops,[])
    planes = np.cumsum([start]+[layer["length_nm"] for layer in stack])*1e-9
    nodes = np.asarray(solid["nodes_m"])
    sample = nodes.copy()
    rows,gaps,blocks = [],[],[]
    local = all(s.get("nodal") for s in stops)
    if not local and any(s.get("nodal") for s in stops):
        raise ValueError("select nodal contact for all spacers together")
    origin,dz = grid["origin_m"][2],grid["spacing_m"][2]
    for stop in stops:
        j = stop["layer"]+1
        if (j>=len(stack)-1 or groups[j] is not None or "continuous_orders" not in stack[j]
                or not groups[j-1] or not groups[j+1]):
            raise ValueError("mean contact requires an isolated empty spacer")
        a,b = planes[j:j+2]
        h = origin+stop["face"]*dz
        if not a-tol<=h<=b+tol:
            raise ValueError("thermal face must lie inside the cold gap")
        def footprint(k):
            guide = stack[k]["guide"]
            return guide["core_nm"],guide.get("center_nm",[0,0]),guide.get("angle_rad",0.)
        if not slide and footprint(j-1)!=footprint(j+1):
            raise ValueError("require coincident cold rectangular contact footprints")
        # Keep nodal thermal interpolation on the proper side of each jump.
        left,right = nodes[:,2]<=a+tol,nodes[:,2]>=b-tol
        sample[left,2] = np.minimum(sample[left,2],h-dz/2)
        sample[right,2] = np.maximum(sample[right,2],h+dz/2)
        if slide:
            from .hybrid_slide import overlay
            points,weights,cells = overlay(solid,groups[j-1],groups[j+1],a,b,tol)
            blocks.append((len(rows),points,cells))
            rows.extend(weights)
            gaps.extend([b-a]*len(weights))
            continue
        if local:
            from .hybrid_local import pairs
            match,triangles = pairs(solid,groups[j-1],groups[j+1],a,b,tol)
            blocks.append((len(rows),match,triangles))
            for l,r in match.items():
                row = np.zeros(len(nodes))
                row[l],row[r] = -1,1
                rows.append(row)
                gaps.append(stack[j]["length_nm"]*1e-9)
            continue
        rows.append(_weights(solid,groups[j+1],b,tol)-_weights(solid,groups[j-1],a,tol))
        gaps.append(stack[j]["length_nm"]*1e-9)
    body,free,nodal,_ = _thermal_solid(grid,temperatures,solid,reference,sample.tolist(),tol)
    B = np.array(rows).reshape(-1,len(nodes))
    initial = np.asarray(body.get("loads_N",np.zeros_like(nodes)))
    def loaded(force):
        f = initial.copy().astype(float)
        f[:,2] += B.T @ force
        model = dict(body,loads_N=f.tolist())
        return model,solve(model)
    def axial(state):
        return np.asarray(state["displacement_m"])[:,2]
    u = axial(free)
    # Small axial translations of the clamps are rigid on each
    # disconnected component. The local elastic response is unchanged.
    shift = np.zeros(len(nodes))
    if block_z_m is not None:
        if not slide or len(block_z_m)!=groups.count(None)+1 or not np.isfinite(block_z_m).all():
            raise ValueError("one finite axial shift per sliding component")
        block = 0
        for ids in groups:
            if ids is None:
                block += 1
            else:
                for i in ids:
                    shift[solid["tetrahedra"][i]] = block_z_m[block]
    g = gaps+B@(u+shift)
    # Unit responses, scaled to avoid enormous auxiliary deflections.
    scale = 1e-6
    C = np.column_stack([B@(axial(loaded(force)[1])-u)/scale
                         for force in np.eye(len(rows))*scale]) if rows else np.zeros((0,0))
    if rows and not np.allclose(C,C.T,rtol=1e-9,atol=1e-12*np.max(abs(C))):
        raise ValueError("nonreciprocal contact compliance")
    if slide:
        from .hybrid_slide import reaction
        force = reaction(C,g,tol)
    else:
        L = np.linalg.cholesky((C+C.T)/2)
        force,_ = nnls(L.T,-np.linalg.solve(L,g)/scale)
        force *= scale
    body,result = loaded(force)
    if block_z_m is not None:
        result = dict(result,clamp_translation_m=shift.tolist())
        for key in ("displacement_m","deformed_m"):
            values = np.array(result[key])
            values[:,2] += shift
            result[key] = values.tolist()
    final = gaps+B@axial(result)
    evidence = []
    for x,y,f in zip(g,final,force):
        if y < -tol or (f>0 and abs(y)>tol):
            raise ValueError("contact complementarity outside tolerance_m")
        evidence.append(dict(free_gap_m=float(x),residual_gap_m=float(y),
                             compression_N=float(f),closed=bool(f>0 or y<=(tol if slide else 0))))
    if local:
        from .hybrid_local import dual
        facets = []
        for stop,(k,match,triangles) in zip(stops,blocks):
            states = evidence[k:k+len(match)]
            if slide:
                from .hybrid_slide import dual as refined
                refined(match,rows[k:k+len(match)],triangles,states,result["deformed_m"])
            else:
                dual(match,triangles,result["deformed_m"],states)
            facets.append(dict(layer=stop["layer"],nodes=states,triangles=triangles,
                               compression_N=math.fsum(v["compression_N"] for v in states),
                               closed=bool(states) and all(v["closed"] for v in states)))
        evidence = facets
    else:
        for s,v in zip(stops,evidence):
            v["layer"] = s["layer"]
    return body,result,nodal,dict(stops=evidence,compliance_m_N=C.tolist(),
                                  sample_nodes_m=sample.tolist(),contact_loads_z_N=(B.T@force).tolist())


def example():
    """Synthetic axial gradient with two closing spacers and a mid-plane clamp."""
    from .hybrid_shared import example as bonded
    case = bonded()
    case["physics_source"] = "OS Physics 1d6bcf4b501c8363d1d39e8699383ac269babc1c"
    band,settings = case["band"],case["settings"]
    band.update(source="synthetic split guide with mean stops",exterior_planes_nm=[-250,750])
    case["receiver"]["reference_planes_nm"] = [-250,-250,750,750]
    layers = band["parameters"]["layers"]
    layers[0]["length_nm"],layers[1]["length_nm"],layers[2]["length_nm"] = .35,499.2,.45
    for i in (0,2):
        settings["materials"][i] = dict(settings["materials"][i],dn_dK=0)
    case["axial_slices"] = [1,2,1]
    settings["thermal"]["faces"]["z-"]["temperature_K"] = 330
    settings["target"]["shape"] = [1,1,11]
    mount = settings["lead_mechanics"]["shared"]
    mount["stops"] = [dict(layer=i,face=f,open_m2K_W=5e-7,closed_m2K_W=1e-7)
                      for i,f in [(0,3),(2,8)]]
    body = mount["solid"]
    base = body["nodes_m"][:4]
    body["nodes_m"] = [[x,y,z*1e-9] for z in (-250,0,.35,249.95,499.55,500,750) for x,y,_ in base]
    body["tetrahedra"] = [[n+4*i for n in cell] for i in (0,2,3,5) for cell in body["tetrahedra"][:6]]
    body["material_ids"] = [0]*24
    body["fixed"] = [i for i in range(84) if i%3!=2 or i//12 in (0,3,6)]
    mount["groups"] = [list(range(6)),None,list(range(6,18)),None,list(range(18,24))]
    return case
