"""Transient material-following finite scatterers with a fixed vacuum Yee lattice."""
import itertools
import json
import math
import sys
import zipfile

from . import open3d, patch_beam, patch_body
from .rcwa import _real, np
from .rcwa_patch_stack import _split


def _cut(faces, axis, limit, sign):
    """Clip convex polygons, closing the cut by its cyclically sorted perimeter."""
    out, cap = [], set()
    for face in faces:
        row = []
        a = face[-1]
        for b in face:
            # Always interpolate from the lower endpoint. Adjacent polygons
            # traverse the shared edge in opposite directions.
            left,right = (a,b) if a[axis]<b[axis] else (b,a)
            if left[axis] < limit < right[axis]:
                p = left + (right-left)*((limit-left[axis])/(right[axis]-left[axis]))
                p[axis] = limit
                cap.add(tuple(p))
                row.append(p)
            if (b[axis]-limit)*sign >= 0:
                row.append(b)
                if b[axis] == limit:
                    cap.add(tuple(b))
            a = b
        if len(row) >= 3:
            out.append(row)
    if len(cap) >= 3:
        c = np.array(sorted(cap))
        u, v = (c-c.mean(0)).T[[(axis+1)%3, (axis+2)%3]]
        out.append(c[np.argsort(np.arctan2(v, u))])
    return out


def _pieces(tet, h, moments=False):
    lo, hi = tet.min(0), tet.max(0)
    for cuts in itertools.product(*(_split(float(a),float(b),h) for a,b in zip(lo,hi))):
        faces = list(itertools.combinations(tet,3))
        for j, (_,a,b) in enumerate(cuts):
            if a > lo[j]:
                faces = _cut(faces,j,a,1)
            if b < hi[j]:
                faces = _cut(faces,j,b,-1)
        if faces:
            center = np.concatenate(faces).mean(0)
            triangles = np.array([[f[0],f[i-1],f[i]] for f in faces for i in range(2,len(f))])
            mass = abs(np.linalg.det(triangles-center))
            volume = float(mass.sum()/6)
            if volume:
                ijk = tuple(c[0] for c in cuts)
                if moments:
                    centroid = (center+mass@triangles.sum(axis=1)/mass.sum())/4
                    yield ijk,volume,centroid
                else:
                    yield ijk,volume


def _mesh(cold, moved, tets, h, *, moments=False):
    if abs(moved).max() > 12*h:
        raise ValueError("place deformed body within ±12 pitches")
    def det(x):
        v = x[tets]
        return np.linalg.det(v[:,1:]-v[:,:1])
    original, current = det(cold),det(moved)
    if min(current/original)<=0:
        raise ValueError("inverted material tetrahedron")
    cells, keys, parts = {},{},[]
    for i,tet in enumerate(moved[tets]):
        pieces = list(_pieces(tet,h,moments))
        if not math.isclose(sum(p[1] for p in pieces),abs(current[i])/6,rel_tol=1e-9):
            raise ArithmeticError("unresolved tetrahedron clipping")
        for ijk,volume,*centroid in pieces:
            cell = cells.setdefault(ijk,len(cells))
            parts.append(dict(box=i//6,tetrahedron=i,cell=cell,volume_nm3=volume))
            if moments:
                tail = np.linalg.solve((tet[1:]-tet[0]).T,centroid[0]-tet[0])
                weights = np.r_[1-tail.sum(),tail]
                if weights.min() < -1e-9:
                    raise ArithmeticError("invalid clipped tetrahedron moment")
                parts[-1].update(basis=weights.tolist(),optical_index=len(parts)-1)
            if len(cells)>128 or len(parts)>8192:
                raise ValueError("limit to 128 cells and 8192 pieces")
    fill = np.bincount([p["cell"] for p in parts],weights=[p["volume_nm3"]/h**3 for p in parts])
    if max(fill)>1+1e-9:
        raise ValueError("overfilled optical cell")
    edges = np.array([[keys.setdefault(e,len(keys)) for e in open3d._edges(c)] for c in cells])
    if len(keys)>640:
        raise ValueError("limit to 640 edges")
    return list(cells),parts,list(keys),edges[[p["cell"] for p in parts]]


def _network(cold, moved, tets, ids, laws, bath):
    """Cell-centred two-point fluxes across bonded and bath triangles."""
    reference = cold[tets]
    volume = abs(np.linalg.det(reference[:,1:]-reference[:,:1])).reshape(-1,6).sum(1)/6
    capacity = volume*1e-27*[_real(laws[i]["capacity_J_m3K"]) for i in ids]
    k = [_real(laws[i]["k_W_mK"]) for i in ids]
    centers = moved[tets].reshape(-1,24,3).mean(1)
    facets = {}
    for i,t in enumerate(tets):
        for tri in itertools.combinations(sorted(t),3):
            facets.setdefault(tri,[]).append(i//6)
    links, sinks = {}, {}
    axis = "xyz".index(bath["axis"])
    plane = _real(bath["plane_nm"],False)
    temp = _real(bath["temperature_K"])
    skew = 0.
    for tri,adj in facets.items():
        if len(adj)==2 and adj[0]==adj[1]:
            continue
        if len(adj)==1 and not np.all(cold[list(tri),axis]==plane):
            continue
        a,b,c = moved[list(tri)]
        normal = np.cross(b-a,c-a)
        area = np.linalg.norm(normal)/2
        normal /= 2*area
        d = (centers[adj]-a)@normal
        if min(abs(d))<=0 or len(adj)==2 and d[0]*d[1]>=0:
            raise ValueError("invalid thermal center projection")
        g = float(area*1e-9/sum(abs(x)/k[j] for x,j in zip(d,adj)))
        if len(adj)==2:
            delta = centers[adj[1]]-centers[adj[0]]
            skew = max(skew,float(np.linalg.norm(np.cross(normal,delta))/np.linalg.norm(delta)))
            pair = tuple(adj)
            links[pair] = links.get(pair,0.)+g
        else:
            sinks[adj[0]] = sinks.get(adj[0],0.)+g
    if not sinks:
        raise ValueError("bath must match exposed reference triangles")
    return dict(links=[[*pair,g] for pair,g in links.items()],
                convection=[[i,g,temp] for i,g in sinks.items()],
                capacity_J_K=capacity.tolist()),skew


def _ledger(results, factors, parts, cells, sites, laws, window):
    keep = np.ones(len(parts),bool)
    if window is not None:
        lo,hi = window
        if len(lo)!=3 or len(hi)!=3 or any(type(x)!=int for x in [*lo,*hi]) or any(
                a>=b for a,b in zip(lo,hi)):
            raise ValueError("give increasing half-open Yee cell ranges")
        p = np.array([cells[r["cell"]] for r in parts])
        keep = ((p>=lo)&(p<hi)).all(1)
    if len(factors)!=len(results) or any(_real(w,False)<0 for w in factors):
        raise ValueError("give a nonnegative power scale per line")
    owner = [r["box"] for r in parts]
    total = np.zeros(len(parts))
    rows = []
    for w,r in zip(factors,results):
        fine = r["fine"]
        q = w*np.array(fine["part_W"])
        total += q
        rows.append(dict(source_W=w*fine["source_W"],balance_W=w*fine["balance_W"],
                         mapped_W=float(q[keep].sum()),omitted_W=float(q[~keep].sum()),
                         coarse_omitted_W=float(w*np.array(r["coarse"]["part_W"])[~keep].sum()),
                         **{k:w*v for k,v in fine["states"]["total"].items()}))
        if "ports" in fine:
            from . import patch_return
            rows[-1]["ports"] = patch_return._scaled(fine["ports"],w)
    out = dict(lines=rows)
    for name,mask in (("mapped",keep),("omitted",~keep)):
        q = np.bincount(owner,weights=total*mask,minlength=len(sites))
        out[name+"_W"] = float(q.sum())
        out["site_"+name+"_W"] = q.tolist()
        out["material_"+name+"_W"] = np.bincount(
            [s["material"] for s in sites],weights=q,minlength=len(laws)).tolist()
        out["depth_"+name+"_W"] = np.bincount([s["ijk"][2] for s in sites],weights=q).tolist()
    return out


def _run(archive, *, case, laws, origin_m, initial_K, intervals, physics_source,
         window=None, max_omitted_W=None):
    from os_physics import solve as physics
    nodes = case.get("nodes",32)
    h,rtol = _real(case["pitch_nm"]),_real(case.get("rtol",.001))
    if (not intervals or not 1<=len(case["lines"])<=32 or type(nodes)!=int or not 12<=nodes<=48
            or len(origin_m)!=3 or not all(isinstance(s,str) and s.strip()
                                            for s in (case["source"],physics_source))
            or max_omitted_W is not None and _real(max_omitted_W,False)<0):
        raise ValueError("check provenance, intervals, origin, lines, nodes and budget")
    for v in origin_m:
        _real(v,False)
    for l in laws:
        if not _real(l["valid_K"][0])<=_real(l["reference_K"])<=_real(l["valid_K"][1]):
            raise ValueError("invalid temperature law")
        for key in ("dn_per_K","dk_per_K","dn_per_Pa"):
            _real(l[key],False)
    body,faces,cold,ids = patch_body._solid(case,laws,origin_m)
    tets = np.array(body["tetrahedra"])
    ref = np.array([laws[i]["reference_K"] for i in ids])
    T = [_real(t) for t in initial_K]
    if len(T)!=len(ids):
        raise ValueError("give one initial temperature per site")
    history = []
    report = dict(history=history,physics_source=physics_source,grid_refinement_verified=False,
                  temporal_refinement_verified=False)
    for index in range(len(intervals)+1):
        if any(not laws[i]["valid_K"][0]<=t<=laws[i]["valid_K"][1] for i,t in zip(ids,T)):
            return dict(report,status="outside_temperature_range")
        _,lines,m = patch_body._deform(case,body,faces,cold,ids,laws,T-ref)
        moved = cold+np.array(m["result"]["displacement_m"])*1e9
        for k in ("ignored_xy_nm","max_face_deviation_nm","face_z_nm"):
            del m[k]
        m["nodes_nm"] = moved.tolist()
        if index==len(intervals):
            return dict(report,status="computed",final_mechanics=m)
        interval = intervals[index]
        dt = _real(interval["duration_s"])
        factors = interval["power_scales"]
        cells,parts,keys,edges = _mesh(cold,moved,tets,h)
        results = [patch_beam._line(l,h,cells,parts,keys,edges,len(ids),None,None,0,nodes,rtol,
                                    finite_body=True) for l in lines]
        ledger = _ledger(results,factors,parts,cells,case["sites"],laws,window)
        step = dict(used_K=T,mechanics=m,ledger=ledger,duration_s=dt,
                    max_change=[r["max_change"] for r in results])
        history.append(step)
        if archive is not None:
            archive.writestr(f"{index}.json",json.dumps(dict(cells=cells,parts=parts,edges=keys,
                 lines=lines),allow_nan=False))
            for j,row in enumerate(results):
                archive.writestr(f"{index}/{j}.json",json.dumps(row,allow_nan=False))
        if any(w and r["status"]!="within_tolerance" for w,r in zip(factors,results)):
            return dict(report,status="unresolved_optical")
        if max_omitted_W is not None and max(ledger["omitted_W"],sum(
                l["coarse_omitted_W"] for l in ledger["lines"]))>max_omitted_W:
            return dict(report,status="outside_window_budget")
        net,skew = _network(cold,moved,tets,ids,laws,interval["bath"])
        request = dict(net,kind="thermal",integrator="exponential",times_s=[0,dt],
                       initial_K=T,power_W=ledger["site_mapped_W"])
        thermal = physics(request)
        ledger.update(thermal["intervals"][0])
        T = thermal["temperature_K"]
        step.update(thermal_request=request,end_K=T,max_skew_sine=skew)


def solve(**job):
    return dict(_run(None,**job),job=job)


def write(filename, **job):
    """Create a trusted archive, one spectrum per thermal interval."""
    with zipfile.ZipFile(filename,"x",compression=zipfile.ZIP_DEFLATED) as archive:
        report = dict(_run(archive,**job),job=job)
        archive.writestr("manifest.json",json.dumps(report,allow_nan=False))
    return report


def read(filename, index, power_scales=None, *, line=None):
    """Reweight incoherent lines on the archived geometry only."""
    with zipfile.ZipFile(filename) as archive:
        report = json.loads(archive.read("manifest.json"))
        if type(index)!=int or not 0<=index<len(report["history"]):
            raise ValueError("interval unavailable")
        data = json.loads(archive.read(f"{index}.json"))
        count = len(data["lines"])
        if line is not None and (type(line)!=int or not 0<=line<count):
            raise ValueError("line unavailable")
        select = list(range(count)) if line is None else [line]
        data["lines"] = [data["lines"][j] for j in select]
        data["results"] = [json.loads(archive.read(f"{index}/{j}.json")) for j in select]
    job = report["job"]
    if power_scales is None:
        power_scales = [job["intervals"][index]["power_scales"][j] for j in select]
    ledger = _ledger(data["results"],power_scales,data["parts"],data["cells"],
                     job["case"]["sites"],job["laws"],job.get("window"))
    unresolved = any(w and r["status"]!="within_tolerance"
                     for w,r in zip(power_scales,data["results"]))
    return dict(data,job=job,step=report["history"][index],run_status=report["status"],
                frozen_ledger=ledger,power_scales=power_scales,
                status="unresolved_optical" if unresolved else "frozen_only")



def angles(filename, index, line, directions, *, power_scale=None, level="fine"):
    """Complex outgoing transverse modes on the lattice dispersion sphere."""
    from . import yee3d, yee_current, yee_modes
    from .rcwa import _pairs
    if level not in ("fine","coarse") or type(line)!=int:
        raise ValueError("select a line and an archived quadrature")
    data = read(filename,index,None if power_scale is None else [power_scale],line=line)
    row = data["lines"][0]
    if "external" in row:
        raise ValueError("use patch_return.redrive for regular-wave archives")
    scale = data["power_scales"][0]
    h = data["job"]["case"]["pitch_nm"]
    t = 2*math.pi*h/row["wavelength_nm"]
    n = np.asarray(directions,dtype=float)
    if (n.ndim!=2 or n.shape[1]!=3 or not len(n) or not np.all(
            abs(np.linalg.norm(n,axis=1)-1)<1e-12)):
        raise ValueError("give unit Cartesian directions on the discrete dispersion sphere")
    q = 2*np.arcsin(t*n/2)
    contrast = np.zeros(len(data["cells"]),complex)
    for p in data["parts"]:
        chi = complex(*row["indices"][p.get("optical_index",p["box"])])**2-1
        contrast[p["cell"]] += chi*p["volume_nm3"]/h**3
    weights = {}
    for ijk,chi in zip(data["cells"],contrast):
        for key in open3d._edges(ijk):
            weights[key] = weights.get(key,0j)+chi/4
    spectrum = np.zeros(n.shape,complex)
    def add(point,axis,value):
        spectrum[:,axis] += value*np.exp(-.5j*(q@point))
    for d in row["drives"]:
        point,axis = yee_current._key(d["ijk"],"xyz".index(d["axis"]))
        add(point,axis,complex(*d["P_over_eps0_V_m"]))
    field = yee_modes._complex(data["results"][0][level]["edge_E_V_m"])
    for (point,axis),e in zip(data["edges"],field):
        add(point,axis,e*weights[tuple(point),axis])
    spectrum -= n*(n*spectrum).sum(axis=1)[:,None]
    # Normalize the transverse Fourier sum by the discrete surface measure.
    spectrum *= (h*1e-9*t*t/(4*math.pi))*np.sqrt(
        scale/(2*yee3d.MU*yee3d.C*np.cos(q/2).prod(axis=1)))[:,None]
    return dict(status=data["status"],run_status=data["run_status"],directions=n.tolist(),
                level=level,power_scale=scale,wavelength_nm=row["wavelength_nm"],
                amplitudes_sqrt_W_sr=_pairs(spectrum),
                power_W_sr=np.sum(abs(spectrum)**2,axis=1).tolist())


def example():
    base = patch_body.example()
    case = base["case"]
    laws = [dict(l,k_W_mK=k,capacity_J_m3K=c) for l,k,c in zip(
            base["laws"],[.6,1.2,2.],[1.1e6,1.8e6,2e6])]
    return dict(case=case,laws=laws,origin_m=base["origin_m"],
                initial_K=[300.]*len(case["sites"]),window=[[-1,-1,-1],[1,1,2]],
                physics_source="OS Physics 8e7ba769ef5b6a571e0d300c05f2d1a668448eca",
                intervals=[dict(duration_s=dt,power_scales=scales,
                                bath=dict(axis="z",plane_nm=65,temperature_K=300.))
                           for dt,scales in [(1e-9,[30000,5000]),(2e-9,[0,15000]),(4e-9,[0,0])]])


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
