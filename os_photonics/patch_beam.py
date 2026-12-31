"""Finite electric sources and individual stripe boxes over a dissipative stack."""
import itertools
import json
import math
import sys

from . import open3d, patch_thermal, yee_current, yee_layers, yee_modes, yee_stack, yee_volume
from .rcwa import _index, _pairs, _real, np
from .rcwa_patch_stack import _split


def _mesh(boxes, h, *, finite_body=False):
    cells, parts = {}, []
    bounds = []
    for i, box in enumerate(boxes):
        a,b = (np.array([_real(x, False) for x in box[k]]) for k in ("low_nm", "high_nm"))
        if (a.shape != (3,) or b.shape != (3,) or np.any(b<=a) or (not finite_body and b[2]>0)
                or min(a)<-12*h or max(b)>12*h):
            raise ValueError("place positive boxes within ±12 pitches" if finite_body else
                             "place positive stripe boxes above z=0 within ±12 pitches")
        if any(np.all((b>lo)&(a<hi)) for lo,hi in bounds):
            raise ValueError("overlapping stripe boxes")
        bounds.append((a,b))
        for cuts in itertools.product(*(_split(float(x),float(y),h) for x,y in zip(a,b))):
            ijk, low, high = zip(*cuts)
            cell = cells.setdefault(ijk,len(cells))
            if len(cells)>128 or len(parts)>=8192:
                raise ValueError("dense limit 128 cells and 8192 pieces")
            parts.append(dict(box=i,cell=cell,low_nm=low,high_nm=high,
                              volume_nm3=math.prod(y-x for x,y in zip(low,high))))
    keys = {}
    edges = np.array([[keys.setdefault(e,len(keys)) for e in open3d._edges(c)] for c in cells])
    if len(keys)>640:
        raise ValueError("dense limit 640 edges")
    return list(cells),parts,list(keys),edges[[p["cell"] for p in parts]]


def _line(line, h, cells, parts, keys, edges, count, first, shape, depth, nodes, rtol,
          *, finite_body=False):
    support = [dict(epsilon_r=1)] if finite_body else line["support"]
    t = 2*math.pi*h/_real(line["wavelength_nm"])
    if not .15<=t<=1 or t*math.sqrt(yee_layers.check(support,absorbing=not finite_body))>=1.9:
        raise ValueError("outside lattice band")
    counts = [s["cells"] for s in support[:-1]]+[depth]
    if sum(counts)>24:
        raise ValueError("limit support window depth to 24 pitches")
    indices = [_index(x) for x in line["indices"]]
    if len(indices)!=count:
        raise ValueError("one complex index per box")
    contrasts = np.array([(indices[p["box"]]**2-1)*p["volume_nm3"]/h**3 for p in parts])
    chi = np.zeros(len(keys),complex)
    np.add.at(chi, edges, contrasts[:,None]/4)
    drives = line["drives"]
    if not 1<=len(drives)<=32:
        raise ValueError("use 1–32 coherent drives per line")
    sources = []
    for d in drives:
        v = d["ijk"]
        if (len(v)!=3 or any(type(i)!=int or abs(i)>12 for i in v)
                or v[2]>=min(c[2] for c in cells) or d["axis"] not in ("x","y","z")):
            raise ValueError("place source edges above stripes within ±12 pitches")
        sources.append(yee_current._key(v,"xyz".index(d["axis"])))
    direct = yee_modes._complex([d["P_over_eps0_V_m"] for d in drives])
    if direct.shape!=(len(drives),) or not direct.any() or len(set(sources))!=len(sources):
        raise ValueError("use distinct edges and a nonzero excitation")
    all_keys = keys+sources
    dx = h*1e-9
    center = .25  # peak phasors, 2*center/Z0 = 1/(2 Z0)
    factor = dx**2*t/(2*yee_stack.MU*yee_stack.C)

    def run(n):
        if finite_body:
            xyz,axis = map(np.array,zip(*all_keys))
            green = open3d._dyadic(t,xyz,axis,n)
            incident = green[:len(keys),len(keys):]@direct
            kernel = green[:len(keys),:len(keys)]*chi
        else:
            link = yee_stack._background(t,n,support,-.5)
            incident = link(sources,keys,direct[:,None])[:,0]
            kernel = link(keys,keys,np.diag(chi))
        field = np.linalg.solve(np.eye(len(keys))-kernel,incident)
        heat = factor*contrasts.imag*np.sum(abs(field[edges])**2,axis=1)/4
        joint = np.zeros((len(all_keys),3),complex)
        joint[len(keys):,0] = direct
        joint[:len(keys),1] = field*chi
        joint[:,2] = joint[:,0]+joint[:,1]
        back = green[len(keys):]@joint if finite_body else link(all_keys,sources,joint)
        work = factor*(direct.conj()@back).imag
        if finite_body:
            up,down,*_ = yee_stack._radiation(
                t,dx,center,n,support,-.5,all_keys,joint,False,[])
            data = dict(negative_z_W=up,positive_z_W=down)
            full = down
        else:
            up,down,high,layer,_,_,flux = yee_stack._radiation(
                t,dx,center,n,support,-.5,all_keys,joint,True,[depth])
            # Finite support volume, x fastest. Integrate edge work on exactly
            # the same mixed drives as the independent whole-plane flux solve.
            summary = dict(nodes=n,layers=support,interface=0)
            state = dict(t=t,keys=all_keys,joint=_pairs(joint))
            local = np.array([factor*np.array(list(yee_volume._intensity(
                state,summary,w,first,shape,counts))) for w in np.eye(3)])
            full = layer.sum(axis=0)+down+high
            data = dict(vacuum_W=up, layer_W=layer.T, halfspace_W=down+high,
                        support_W=full, tail_W=flux[0], window_W=local,
                        outside_xy_W=full-flux[0]-local.sum(axis=(1,2,3)))
        states = {}
        for i,key in enumerate(("background","induced","total","interference")):
            states[key] = {k:(v[i] if i<3 else v[2]-v[0]-v[1]).tolist() for k,v in data.items()}
        balance = work[2]-up[2]-full[2]-heat.sum()
        residual = abs(field-incident-kernel@field).max()/abs(direct).max()
        return dict(nodes=n,states=states,part_W=heat.tolist(),edge_E_V_m=_pairs(field),
                    background_source_W=float(work[0]),source_W=float(work[2]),
                    source_change_W=float(work[1]),balance_W=float(balance),
                    background_balance_W=float(work[0]-up[0]-full[0]),residual=float(residual))

    coarse,fine = run(nodes),run(nodes*2)
    scale = max(fine["source_W"],fine["background_source_W"])
    if not scale>0:
        raise ArithmeticError("source work unresolved")
    changes = {k:float(np.sum(abs(np.array(fine[k])-coarse[k]))/scale)
               for k in ("source_W","background_source_W","part_W")}
    for state,records in fine["states"].items():
        changes[state] = max(float(np.sum(abs(np.array(v)-coarse["states"][state][k]))/scale)
                             for k,v in records.items())
    changes.update(balance=abs(fine["balance_W"])/scale,
                   background_balance=abs(fine["background_balance_W"])/scale,
                   residual=fine["residual"],
                   field=float(abs(yee_modes._complex(fine["edge_E_V_m"])-
                                   yee_modes._complex(coarse["edge_E_V_m"])).max()/abs(direct).max()))
    return dict(coarse=coarse,fine=fine,changes=changes,max_change=max(changes.values()),
                status="within_tolerance" if max(changes.values())<=rtol else "unresolved")


def solve(*,source,pitch_nm,boxes,lines,first,shape,depth,nodes=24,rtol=.001):
    """Incoherent sum across finite-array drives in independent spectral channels."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    h = _real(pitch_nm)
    _real(rtol)
    if (not isinstance(source,str) or not source.strip() or not 1<=len(lines)<=32
            or not 1<=len(boxes)<=256 or type(nodes)!=int or not 12<=nodes<=48
            or type(depth)!=int or not 1<=depth<=24 or len(first)!=2 or len(shape)!=2
            or any(type(i)!=int or type(n)!=int or not 1<=n<=24 or i< -12 or i+n>12
                   for i,n in zip(first,shape))):
        raise ValueError("invalid case or sampling budget")
    cells,parts,keys,edges = _mesh(boxes,h)
    for line in lines:
        if [s["cells"] for s in line["support"][:-1]]!=[s["cells"] for s in lines[0]["support"][:-1]]:
            raise ValueError("keep support geometry fixed across lines")
    rows = [_line(line,h,cells,parts,keys,edges,len(boxes),first,shape,depth,nodes,rtol)
            for line in lines]
    total = [row["fine"]["states"]["total"] for row in rows]
    report = dict(source=source,pitch_nm=h,boxes=boxes,lines=lines,first=first,shape=shape,
                  depth=depth,nodes=nodes,rtol=rtol,cells=cells,parts=parts,edges=keys,
                  results=rows,grid_refinement_verified=False,
                  part_W=np.sum([row["fine"]["part_W"] for row in rows],axis=0).tolist(),
                  window_W=np.sum([r["window_W"] for r in total],axis=0).tolist(),
                  omitted_W=sum(r["outside_xy_W"]+r["tail_W"] for r in total),
                  status="within_tolerance" if all(r["status"]=="within_tolerance"
                                                   for r in rows) else "unresolved")
    json.dumps(report,allow_nan=False)
    return report


def example():
    boxes = [dict(low_nm=[x,4,-34],high_nm=[x+w,36,0]) for x,w in ((2,32),(49,25))]
    drives = [dict(ijk=[0,0,-3],axis="x",P_over_eps0_V_m=[2e6,0]),
              dict(ijk=[1,1,-3],axis="y",P_over_eps0_V_m=[0,1e6])]
    lines = [dict(wavelength_nm=w,indices=[[n,.03],[n,.02]],drives=drives,
                  support=[dict(cells=1,epsilon_r=[1.69,.12]),dict(epsilon_r=[2.25,.25])])
             for w,n in ((600,1.6),(660,1.54))]
    return dict(source="synthetic finite emitter",pitch_nm=40,boxes=boxes,lines=lines,
                first=[-1,-1],shape=[4,3],depth=2)


def _return(case, laws, temps):
    boxes = []
    lines = [dict(row,indices=[]) for row in case["lines"]]
    for i,(box,law,temp) in enumerate(zip(case["boxes"],laws,temps)):
        delta = float(temp)-law["reference_K"]
        anchor = np.array(law["anchor_nm"])
        stretch = 1+delta*np.array(law["alpha_per_K"])
        if np.any(stretch<=0):
            raise ValueError("invalid thermal stretch")
        boxes.append({k:(anchor+(np.array(box[k])-anchor)*stretch).tolist()
                      for k in ("low_nm","high_nm")})
        for line,ref in zip(lines,case["lines"]):
            index = _index(ref["indices"][i])+delta*complex(law["dn_per_K"],law["dk_per_K"])
            line["indices"].append([index.real,index.imag])
    return dict(case,boxes=boxes,lines=lines)


def steady(*,case,grid,origin_m,laws,max_steps,tolerance_K,relaxation=1.,max_omitted_W=None):
    """Box-wise free dilation and thermo-optics on a fixed thermal grid."""
    from os_physics import solve as thermal
    _real(tolerance_K)
    if max_omitted_W is not None and _real(max_omitted_W, False)<0:
        raise ValueError("expected a nonnegative window budget in W")
    if (type(max_steps)!=int or max_steps<1 or _real(relaxation)>1
            or len(laws)!=len(case["boxes"])
            or any(len(r["indices"])!=len(laws) for r in case["lines"])):
        raise ValueError("require positive steps, relaxation <= 1 and one law and index per box")
    for law in laws:
        a,b = law["valid_K"]
        if (not 0<a<=law["reference_K"]<=b<math.inf or len(law["alpha_per_K"])!=3
                or len(law["anchor_nm"])!=3 or not all(math.isfinite(x) for x in
                [*law["anchor_nm"],*law["alpha_per_K"],law["dn_per_K"],law["dk_per_K"]])):
            raise ValueError("invalid temperature law")
    used = np.array([law["reference_K"] for law in laws],float)
    history = []
    common = dict(history=history,laws=laws,origin_m=origin_m,tolerance_K=tolerance_K,
                  relaxation=relaxation,cold_case=case,max_omitted_W=max_omitted_W,
                  thermal_domain="boxes_and_support_window_only")
    for _ in range(max_steps):
        optical = solve(**_return(case,laws,used))
        report = dict(common,optical=optical,used_K=used.tolist())
        if optical["status"]!="within_tolerance":
            return dict(report,status="unresolved_optical")
        if max_omitted_W is not None and abs(optical["omitted_W"])>max_omitted_W:
            return dict(report,status="outside_window_budget")
        parts = optical["parts"]
        window = np.array(optical["window_W"])
        offset = np.r_[case["first"],0]
        h = case["pitch_nm"]
        voxels = []
        for ijk in np.ndindex(window.shape):
            corner = offset+ijk[::-1]
            voxels.append(dict(low_nm=h*corner,high_nm=h*(corner+1)))
        overlaps = list(patch_thermal._map(parts+voxels,grid,origin_m))
        coverage = [float(w.sum()) for _,w in overlaps]
        if any(abs(x-1)>1e-10 for x in coverage):
            return dict(report,status="incomplete_coverage",coverage=coverage)
        power = np.zeros(math.prod(grid["shape"]))
        for value,(ids,w) in zip(itertools.chain(optical["part_W"],window.flat),overlaps):
            power[ids] += value*w
        heated = dict(grid,generation_W_m3=(power/math.prod(grid["spacing_m"])).tolist())
        result = thermal(dict(kind="thermal",grid=heated))
        field = np.array(result["temperature_K"])
        totals,volumes = np.zeros((2,len(laws)))
        for p,(ids,w) in zip(parts,overlaps):
            i = p["box"]
            volumes[i] += p["volume_nm3"]
            totals[i] += p["volume_nm3"]*(field[ids]@w)
        proposal = totals/volumes
        residual = float(abs(proposal-used).max())
        report.update(grid=heated,thermal=result)
        history.append(dict(used_K=used.tolist(),proposal_K=proposal.tolist(),residual_K=residual,
                            mapped_W=float(power.sum()),patch_W=sum(optical["part_W"]),
                            window_W=float(window.sum()),omitted_W=optical["omitted_W"]))
        if any(not law["valid_K"][0]<=x<=law["valid_K"][1] for x,law in zip(proposal,laws)):
            return dict(report,status="outside_temperature_range")
        if residual<=tolerance_K:
            return dict(report,status="converged")
        used += relaxation*(proposal-used)
    return dict(report,status="unresolved")


def hot_example():
    case = example()
    grid = dict(frame="bench",origin_m=[-40e-9]*3,spacing_m=[40e-9]*3,
                shape=[4,3,4],k_W_mK=1.,faces={"z+":dict(temperature_K=300.)})
    laws = [dict(reference_K=300.,valid_K=[295.,320.],dn_per_K=.001,dk_per_K=.0001,
                 anchor_nm=[x,20,0],alpha_per_K=[1e-4]*3) for x in (18,61.5)]
    return dict(case=case,grid=grid,origin_m=[0.,0.,0.],laws=laws,max_steps=8,tolerance_K=1e-5)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
