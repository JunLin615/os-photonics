"""Finite heterogeneous Yee scatterer coupled to a tetrahedral bench solid."""
import itertools
import json
import math
import sys

from . import patch_beam, patch_thermal
from .rcwa import _index, _real, np


def scatter(*, source, pitch_nm, boxes, lines, nodes=32, rtol=.001):
    """Open vacuum on all sides. Boxes can straddle a common lattice plane."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    h = _real(pitch_nm)
    _real(rtol)
    if (not isinstance(source,str) or not source.strip() or type(nodes)!=int
            or not 12<=nodes<=48 or not 1<=len(lines)<=32 or not 1<=len(boxes)<=512
            or any(set(l)!={"indices","drives","wavelength_nm"} for l in lines)):
        raise ValueError("supply provenance, finite boxes, spectral drives and 12..48 nodes")
    cells,parts,keys,edges = patch_beam._mesh(boxes,h,finite_body=True)
    rows = [patch_beam._line(l,h,cells,parts,keys,edges,len(boxes),None,None,0,nodes,rtol,
                             finite_body=True) for l in lines]
    return dict(source=source,boxes=boxes,parts=parts,cells=cells,edges=keys,lines=lines,
                pitch_nm=h,nodes=nodes,rtol=rtol,results=rows,grid_refinement_verified=False,
                status="within_tolerance" if all(r["status"]=="within_tolerance" for r in rows)
                else "unresolved")


def _solid(case, laws, origin):
    # Six Freudenthal tetrahedra per occupied prism, with common face diagonals.
    axes = [np.array([_real(x,False) for x in a],float) for a in case["axes_nm"]]
    if len(axes)!=3 or any(len(a)<2 or min(np.diff(a))<=0 for a in axes):
        raise ValueError("give increasing x,y,z edges")
    sites = case["sites"]
    if not 1<=len(sites)<=512:
        raise ValueError("supply 1..512 occupied sites")
    seen,nodes,tets,faces,ids = set(),{},[],[],[]
    def node(p):
        return nodes.setdefault(tuple(p),len(nodes))
    for site in sites:
        p,mid = site["ijk"],site["material"]
        if (len(p)!=3 or any(type(i)!=int or not 0<=i<len(a)-1 for i,a in zip(p,axes))
                or tuple(p) in seen or type(mid)!=int or not 0<=mid<len(laws)):
            raise ValueError("invalid or repeated site or unknown material")
        seen.add(tuple(p))
        ids.append(mid)
        x,y,z = np.eye(3,dtype=int)
        for a,b,c in itertools.permutations((x,y,z)):
            tets.append([node(p),node(p+a),node(p+a+b),node(p+a+b+c)])
        faces.append([[node(v),node(v+x),node(v+y),node(v+x+y)] for v in (p+0*z,p+z)])
    fixed = []
    for p in case["clamp_nodes"]:
        if len(p)!=3 or any(type(i)!=int for i in p) or tuple(p) not in nodes:
            raise ValueError("clamp an occupied node")
        fixed.extend(3*nodes[tuple(p)]+j for j in range(3))
    if not fixed or len(set(fixed))!=len(fixed):
        raise ValueError("provide distinct clamped nodes")
    xyz = np.array([[a[i] for i,a in zip(p,axes)] for p in nodes])
    body = dict(kind="solid",frame="bench",nodes_m=(xyz*1e-9+origin).tolist(),
                tetrahedra=tets,fixed=fixed,material_ids=np.repeat(ids,6).tolist(),
                materials=[{k:l[k] for k in ("E_Pa","nu","alpha_per_K")} for l in laws])
    return body,np.array(faces),xyz,ids


def _deform(case,body,faces,xyz,ids,laws,delta):
    from os_physics import solve
    request = dict(body,cell_mean_K=np.repeat(delta,6).tolist())
    result = solve(request)
    stress = np.array(result["stress_Pa"])[:,:3].reshape(-1,6,3).mean(axis=(1,2))
    motion = np.array(result["displacement_m"])*1e9
    face = motion[faces,2]
    # Use the exact mean on the two triangles (shared diagonal 0--3).
    mean = (face@[2.,1.,1.,2.])/6
    z = xyz[faces[:,:,0],2]+mean
    boxes = [dict(low_nm=[*xyz[p,:2].tolist(),float(a)],high_nm=[*xyz[q,:2].tolist(),float(b)])
             for ((p,_,_,_),(_,_,_,q)),(a,b) in zip(faces,z)]
    lines = []
    for l in case["lines"]:
        if set(l)!={"indices","drives","wavelength_nm"} or len(l["indices"])!=len(laws):
            raise ValueError("one index per material for each line, no half-space")
        cold = list(map(_index,l["indices"]))
        indices = []
        for i,d,s in zip(ids,delta,stress):
            law = laws[i]
            n = cold[i]+d*complex(law["dn_per_K"],law["dk_per_K"])+s*law["dn_per_Pa"]
            indices.append([float(n.real),float(n.imag)])
        lines.append(dict(l,indices=indices))
    return boxes,lines,dict(request=request,result=result,mean_stress_Pa=stress.tolist(),
            face_z_nm=z.tolist(),max_face_deviation_nm=float(abs(face-mean[:,:,None]).max()),
            ignored_xy_nm=float(np.linalg.norm(motion[:,:2],axis=1).max()))


def _map(optical,grid,origin,sites,laws):
    parts = optical["parts"]
    overlaps = list(patch_thermal._map(parts,grid,origin))
    coverage = np.array([w.sum() for _,w in overlaps]).clip(0,1)
    owner = np.array([p["box"] for p in parts])
    def aggregate(a):
        return np.bincount(owner,weights=a,minlength=len(sites))
    volume = np.array([p["volume_nm3"] for p in parts])
    covered = aggregate(volume*coverage)
    def transfer(level):
        watts = np.zeros(math.prod(grid["shape"]))
        total = np.zeros(len(parts))
        lines = []
        for r in optical["results"]:
            d = r[level]
            heat = np.asarray(d["part_W"])
            total += heat
            lines.append(dict(source_W=d["source_W"],**d["states"]["total"],
                              mapped_W=float(heat@coverage),omitted_W=float(heat@(1-coverage)),
                              balance_W=d["balance_W"]))
        for value,(ix,w) in zip(total,overlaps):
            watts[ix] += value*w
        return watts,lines,aggregate(total*coverage),aggregate(total*(1-coverage))
    before,previous,_,old = transfer("coarse")
    watts,lines,mapped,missing = transfer("fine")
    ledger = dict(lines=lines,coarse_lines=previous,mapped_W=float(watts.sum()),
                  mapped_change_W=float(abs(before-watts).sum()),omitted_W=float(missing.sum()),
                  coarse_omitted_W=float(old.sum()),balance_W=math.fsum(l["balance_W"] for l in lines),
                  site_coverage=(covered/aggregate(volume)).tolist(),
                  site_mapped_W=mapped.tolist(),site_omitted_W=missing.tolist())
    for name,group,count in (("material",[s["material"] for s in sites],len(laws)),
                             ("depth",[s["ijk"][2] for s in sites],1+max(s["ijk"][2] for s in sites))):
        for k,v in (("mapped",mapped),("omitted",missing)):
            ledger[name+"_"+k+"_W"] = np.bincount(group,weights=v,minlength=count).tolist()

    def temperatures(field):
        local = np.array([field[ix]@w for ix,w in overlaps])
        return aggregate(local*volume)/covered
    return ledger,watts,temperatures


def solve(*,case,laws,grid,origin_m,max_steps,tolerance_K,relaxation=1.,max_omitted_W=None):
    """Lagged thermal and mechanical return. Fixed thermal grid, moving optical faces."""
    from os_physics import solve as physics
    _real(tolerance_K)
    if (type(max_steps)!=int or max_steps<1 or _real(relaxation)>1 or not laws or
            (max_omitted_W is not None and _real(max_omitted_W,False)<0)):
        raise ValueError("invalid steps, relaxation, laws or omission budget")
    list(patch_thermal._map([],grid,origin_m))
    for law in laws:
        lo,hi = law["valid_K"]
        if not 0<_real(lo)<=_real(law["reference_K"])<=_real(hi):
            raise ValueError("invalid temperature law")
        for k in ("dn_per_K","dk_per_K","dn_per_Pa"):
            _real(law[k],False)
    body,faces,xyz,ids = _solid(case,laws,origin_m)
    reference = np.array([laws[i]["reference_K"] for i in ids],float)
    used = reference.copy()
    history = []
    common = dict(case=case,laws=laws,origin_m=origin_m,thermal_grid=grid,max_steps=max_steps,
                  tolerance_K=tolerance_K,relaxation=relaxation,max_omitted_W=max_omitted_W,
                  history=history,optical_domain="finite_body_in_vacuum",
                  thermal_domain="covered_site_means",grid_refinement_verified=False)
    for _ in range(max_steps):
        boxes,lines,mechanics = _deform(case,body,faces,xyz,ids,laws,used-reference)
        optical = scatter(boxes=boxes,lines=lines,source=case["source"],pitch_nm=case["pitch_nm"],
                          nodes=case.get("nodes",32),rtol=case.get("rtol",.001))
        report = dict(common,mechanics=mechanics,optical=optical,used_K=used.tolist())
        if optical["status"]!="within_tolerance":
            return dict(report,status="unresolved_optical")
        ledger,watts,temperatures = _map(optical,grid,origin_m,case["sites"],laws)
        report["ledger"] = ledger
        if max_omitted_W is not None and max(ledger["coarse_omitted_W"],
                                              ledger["omitted_W"])>max_omitted_W:
            return dict(report,status="outside_window_budget")
        if min(ledger["site_coverage"])<=0:
            return dict(report,status="incomplete_coverage")
        heated = dict(grid,generation_W_m3=(watts/math.prod(grid["spacing_m"])).tolist())
        thermal = physics(dict(kind="thermal",grid=heated))
        generation = math.fsum(thermal["power_W"])
        removed = math.fsum(thermal["environment_W"])+math.fsum(thermal["sink_W"])
        ledger.update(removed_W=removed,boundary_input_W=generation-ledger["mapped_W"],
                      thermal_balance_W=generation-removed)
        proposal = temperatures(np.array(thermal["temperature_K"]))
        residual = float(abs(proposal-used).max())
        report.update(grid=heated,thermal=thermal)
        history.append(dict(proposal_K=proposal.tolist(),used_K=used.tolist(),residual_K=residual,
                            mapped_W=ledger["mapped_W"],omitted_W=ledger["omitted_W"]))
        if any(not laws[i]["valid_K"][0]<=t<=laws[i]["valid_K"][1] for i,t in zip(ids,proposal)):
            return dict(report,status="outside_temperature_range")
        if residual<=tolerance_K:
            return dict(report,status="converged")
        used += relaxation*(proposal-used)
    return dict(report,status="unresolved")


def example():
    from . import patch_bend
    base = patch_bend.example()
    sites = [dict(ijk=[i,j,k],material=k) for k in range(3) for j in range(2)
             for i in range(3) if k or i!=1]
    lines = [dict(wavelength_nm=l["wavelength_nm"],drives=l["drives"],indices=[l["indices"][0],[1.33,.04],[1.5,.06]])
             for l in base["case"]["lines"]]
    case = dict(source="synthetic finite patterned plate",pitch_nm=40,
                axes_nm=[[-35,5,45,75],[-34,0,34],[-24,0,25,65]],sites=sites,lines=lines,
                clamp_nodes=[[i,j,3] for i in range(4) for j in range(3)])
    grid = dict(frame="bench",origin_m=[-30e-9,-40e-9,-30e-9],shape=[4,4,5],
                spacing_m=[25e-9,20e-9,20e-9],k_W_mK=[.6]*32+[1.2]*48,
                faces={"z+":dict(temperature_K=300.)})
    return dict(case=case,laws=base["laws"][:1]+base["support_laws"],origin_m=[0.]*3,
                grid=grid,max_steps=8,tolerance_K=1e-6)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
