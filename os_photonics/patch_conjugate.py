"""Material P1 heat and moving Yee optics, with conjugate transfers."""
import itertools
import json
import os
from pathlib import Path
import sys
import tempfile
import zipfile

from . import patch_motion as motion, patch_body, patch_beam
from .rcwa import np, _real, _index


def _thermal(cold, moved, tets, ids, laws, bath):
    """Lumped material mass, spatial conductivity and exposed Robin facets."""
    mass = np.zeros(len(cold))
    matrix = np.zeros((len(cold),len(cold)))
    sink = mass.copy()
    facets = {}
    axis = "xyz".index(bath["axis"])
    plane = _real(bath["plane_nm"],False)
    film = _real(bath["film_W_m2K"])
    for t,i in zip(tets,ids):
        r = cold[t]-cold[t[0]]
        x = moved[t]-moved[t[0]]
        grad = np.linalg.inv(np.column_stack((np.ones(4),x)))[1:]
        mass[t] += abs(np.linalg.det(r[1:]))/24*1e-27*laws[i]["capacity_J_m3K"]
        k = laws[i]["tensor_W_mK"]
        matrix[np.ix_(t,t)] += (grad.T@k@grad)*(abs(np.linalg.det(x[1:]))/6*1e-9)
        for face in itertools.combinations(sorted(t),3):
            if np.all(cold[list(face),axis]==plane):
                facets[face] = facets.get(face,0)+1
    for face,n in facets.items():
        if n==1:
            a,b,c = moved[list(face)]
            sink[list(face)] += film*1e-18*np.linalg.norm(np.cross(b-a,c-a))/6
    if not sink.any():
        raise ValueError("bath must match an exposed reference face")
    return mass,matrix,sink


def _advance(net, T, power, ambient, dt):
    mass,K,g = net
    root = np.sqrt(mass)
    rate,V = np.linalg.eigh((K+np.diag(g))/root[:,None]/root)
    # Integrate a frozen operator in mass-scaled coordinates. Use series
    # for a thermally isolated component or a very short interval.
    x = -rate*dt
    phi = np.ones_like(x)
    np.divide(np.expm1(x),x,out=phi,where=x!=0)
    psi = .5+x/6+x*x/24
    np.divide(phi-1,x,out=psi,where=abs(x)>1e-4)
    delta = T-ambient
    slope = V.T@((power-K@delta-g*delta)/root)
    change = V@(dt*phi*slope)/root
    average = delta+V@(dt*psi*slope)/root
    stored = float(mass@change)
    out = float(g@average*dt)
    energy = float(power.sum()*dt)
    return T+change,dict(input_J=energy,stored_J=stored,environment_J=out,
                         imbalance_J=energy-stored-out)


def _freeze(mesh, job, segment, T, *, external=None, thermal_start=None, extract=None):
    from os_physics import solve as physics
    body,cold,tets,ids = mesh
    laws,case = job["laws"],job["case"]
    h,nodes,rtol = case["pitch_nm"],case.get("nodes",32),case.get("rtol",.001)
    interval = job["intervals"][segment]
    ref = np.array([laws[i]["reference_K"] for i in ids])
    request = dict(body,cell_mean_K=(T[tets].mean(1)-ref).tolist())
    solid = physics(request)
    moved = cold+np.asarray(solid["displacement_m"])*1e9
    stress = np.array(solid["stress_Pa"])[:,:3].mean(1)
    cells,parts,keys,edges = motion._mesh(cold,moved,tets,h,moments=True)
    tet = np.array([p["tetrahedron"] for p in parts])
    basis = np.array([p["basis"] for p in parts])
    local = (basis*T[tets[tet]]).sum(1)
    lines,results = [],[]
    optical = [dict(p,box=p["optical_index"]) for p in parts]
    for j_line,l in enumerate(case["lines"]):
        if (set(l) not in ({"indices","drives","wavelength_nm"},{"indices","external","wavelength_nm"})
                or len(l["indices"])!=len(laws)):
            raise ValueError("one reference index per material in vacuum")
        base = list(map(_index,l["indices"]))
        indices = []
        for j,temp in zip(tet,local):
            i = ids[j]
            law = laws[i]
            slope = complex(law["dn_per_K"],law["dk_per_K"])
            n = base[i]+(temp-ref[j])*slope+stress[j]*law["dn_per_Pa"]
            indices.append([float(n.real),float(n.imag)])
        line = dict(l,indices=indices)
        lines.append(line)
        if "external" in line:
            from . import patch_return
            args = line,h,parts,keys,edges,nodes,rtol
            results.append(patch_return._line(*args) if external is None else external(j_line,*args))
            continue
        results.append(patch_beam._line(line,h,cells,optical,keys,edges,len(parts),
                       None,None,0,nodes,rtol,finite_body=True))
    factors = interval["power_scales"]
    window = job.get("window")
    ledger = motion._ledger(results,factors,parts,cells,case["sites"],laws,window)
    heat = sum(w*np.array(r["fine"]["part_W"]) for w,r in zip(factors,results))
    keep = np.ones(len(tet),bool)
    if window is not None:
        p = np.array([cells[r["cell"]] for r in parts])
        keep = ((p>=window[0])&(p<window[1])).all(1)
    volume = np.array([p["volume_nm3"] for p in parts])
    for key,mask in (("mapped",keep),("omitted",~keep)):
        ledger["material_"+key+"_nm3"] = np.bincount(ids[tet],weights=volume*mask,
                                                      minlength=len(laws)).tolist()
    if extract is not None:
        heat = extract(ledger,parts,results,keep)
    power = np.zeros_like(T)
    np.add.at(power,tets[tet],basis*(heat*keep)[:,None])
    ledger["conjugacy_W_K"] = float(T@power-local@(heat*keep))
    status = "computed"
    limit = job.get("max_omitted_W")
    if any(w and r["status"]!="within_tolerance" for w,r in zip(factors,results)):
        status = "unresolved_optical"
    elif limit is not None and max(ledger["omitted_W"],sum(
            r["coarse_omitted_W"] for r in ledger["lines"]))>limit:
        status = "outside_window_budget"
    step = dict(segment=segment,used_K=T.tolist(),power_W=power.tolist(),ledger=ledger,
                max_change=[r["max_change"] for r in results],status=status,
                mechanics=dict(request=request,result=solid,nodes_nm=moved.tolist()))
    data = dict(cells=cells,parts=parts,edges=keys,lines=lines,part_K=local.tolist())
    net = _thermal(cold,moved,tets,ids,laws,interval["bath"])
    def evolve(dt):
        end,q = _advance(net,T if thermal_start is None else thermal_start,power,interval["bath"]["temperature_K"],dt)
        return end,dict(step,duration_s=dt,end_K=end.tolist(),ledger=dict(ledger,**q))
    return step,evolve,(data,results)


def _prepare(job):
    case,laws = job["case"],job["laws"]
    nodes = case.get("nodes",32)
    if (not job["intervals"] or not 1<=len(case["lines"])<=32 or type(nodes)!=int
            or not 12<=nodes<=48 or len(job["origin_m"])!=3
            or not all(s.strip() for s in (case["source"],job["physics_source"]))
            or type(job["max_depth"])!=int or not 0<=job["max_depth"]<=20
            or job.get("max_omitted_W") is not None and _real(job["max_omitted_W"],False)<0):
        raise ValueError("invalid source, depth, origin, budget or quadrature")
    _real(case["pitch_nm"])
    _real(case.get("rtol",.001))
    _real(job["tolerance_K"])
    for v in job["origin_m"]:
        _real(v,False)
    for row in job["intervals"]:
        _real(row["duration_s"])
        _real(row["bath"]["temperature_K"])
    for law in laws:
        _real(law["capacity_J_m3K"])
        for k in ("dn_per_K","dk_per_K","dn_per_Pa"):
            _real(law[k],False)
        lo,hi = law["valid_K"]
        if not _real(lo)<=_real(law["reference_K"])<=_real(hi):
            raise ValueError("invalid material range")
        k = np.asarray(law["tensor_W_mK"],float)
        if (k.shape!=(3,3) or not np.isfinite(k).all() or not np.array_equal(k,k.T)
                or np.linalg.eigvalsh(k)[0]<=0):
            raise ValueError("require symmetric positive definite spatial conductivity")
    body,_,cold,ids = patch_body._solid(case,laws,job["origin_m"])
    if len(cold)>512:
        raise ValueError("dense thermal limit of 512 nodes")
    return body,cold,np.array(body["tetrahedra"]),np.repeat(ids,6)


def _save(path,job,steps,fields,state,attempts):
    # Publish only complete pairs. A reader can reuse patch_motion.read/angles.
    intervals = [dict(job["intervals"][r["segment"]],duration_s=r["duration_s"]) for r in steps]
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        filename = Path(tmp)/"pair.zip"
        with zipfile.ZipFile(filename,"x",compression=zipfile.ZIP_DEFLATED) as z:
            def put(name,value):
                z.writestr(name+".json",json.dumps(value,allow_nan=False))
            put("manifest",dict(status="computed",job=dict(job,intervals=intervals),history=steps,
                                original=job,restart=state,attempts=attempts))
            for i,(data,results) in enumerate(fields):
                put(str(i),data)
                for j,r in enumerate(results):
                    put(f"{i}/{j}",r)
        os.link(filename,path)


def _checkpoints(directory, job=None):
    state = None
    for i,path in enumerate(sorted(directory.glob("*.zip"))):
        if path.name!=f"{i:09}.zip":
            raise ValueError("missing or misordered checkpoint")
        with zipfile.ZipFile(path) as archive:
            m = json.loads(archive.read("manifest.json"))
            if archive.testzip() is not None:
                raise ValueError("damaged checkpoint")
        if job is None:
            job = m["original"]
        if state is None:
            state = dict(segment=0,tick=0,depth=0,node_K=job["initial_node_K"])
        a,b = m["history"]
        trial = m["attempts"][0]
        if (m["original"]!=job or state["segment"]>=len(job["intervals"])
                or any(trial[k]!=state[k] for k in ("segment","tick","depth"))
                or a["used_K"]!=state["node_K"] or a["end_K"]!=b["used_K"]
                or b["end_K"]!=m["restart"]["node_K"]):
            raise ValueError("restart input, clock or node mismatch")
        state = m["restart"]
        yield i,path,m


def nodes_nm(*, case, laws, origin_m, **unused):
    """Reference positions in node order, relative to origin_m."""
    return patch_body._solid(case,laws,origin_m)[2].tolist()


def _run(directory,job,pairs):
    if pairs is not None and (type(pairs)!=int or pairs<1):
        raise ValueError("pairs must be a positive integer")
    job = json.loads(json.dumps(job,allow_nan=False))
    mesh = _prepare(job)
    body,cold,tets,ids = mesh
    valid = np.array([job["laws"][i]["valid_K"] for i in ids])
    def inside(T):
        return bool(((T[tets]>=valid[:,0,None])&(T[tets]<=valid[:,1,None])).all())
    state = dict(segment=0,tick=0,depth=0,node_K=[_real(t) for t in job["initial_node_K"]])
    if len(state["node_K"])!=len(cold):
        raise ValueError("one initial temperature per solid node")
    history,attempts = [],[]
    def report(status,**extra):
        return dict(status=status,job=job,history=history,attempts=attempts,state=state,
                    grid_refinement_verified=False,temporal_refinement_verified=False,**extra)
    if directory is not None:
        for _,_,m in _checkpoints(directory,job):
            history.extend(m["history"])
            attempts.extend(m["attempts"])
            state = m["restart"]
    ticks = 2**job["max_depth"]
    pending = []
    while state["segment"]<len(job["intervals"]):
        s,tick,d = (state[k] for k in ("segment","tick","depth"))
        T = np.array(state["node_K"],float)
        if not inside(T):
            return report("outside_temperature_range")
        first,evolve,fields = _freeze(mesh,job,s,T)
        if first["status"]!="computed":
            return report(first["status"],failed=first)
        while True:
            dt = job["intervals"][s]["duration_s"]/2**d
            full,_ = evolve(dt)
            mid,a = evolve(dt/2)
            trial = dict(segment=s,tick=tick,depth=d,duration_s=dt)
            attempts.append(trial)
            pending.append(trial)
            if inside(mid):
                second,finish,other = _freeze(mesh,job,s,mid)
                if second["status"]!="computed":
                    return report(second["status"],failed=second)
                end,b = finish(dt/2)
                trial["difference_K"] = float(abs(full-end).max())
                if inside(end) and trial["difference_K"]<=job["tolerance_K"]:
                    break
                trial["reason"] = "unresolved_time" if inside(end) else "outside_temperature_range"
            else:
                trial["reason"] = "outside_temperature_range"
            if d==job["max_depth"]:
                return report(trial["reason"],failed=trial)
            d += 1
        step = ticks//2**d
        tick += step
        if tick==ticks:
            s,tick = s+1,0
        if d and tick%(2*step)==0 and trial["difference_K"]<=job["tolerance_K"]/4:
            d -= 1
        state = dict(segment=s,tick=tick,depth=d,node_K=end.tolist())
        if directory is not None:
            _save(directory/f"{len(history)//2:09}.zip",job,[a,b],[fields,other],state,pending)
        pending = []
        history.extend([a,b])
        if pairs is not None:
            pairs -= 1
            if pairs==0 and s<len(job["intervals"]):
                return report("paused")
    return report("computed")


def solve(**job):
    return _run(None,job,None)


def write(directory, *, pairs=None, **job):
    Path(directory).mkdir()
    return _run(Path(directory),job,pairs)


def resume(directory, *, pairs=None, **job):
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(directory)
    return _run(directory,job,pairs)


def receive(directory, *, directions, weights_sr, mode, source):
    """Project archived spectra onto an external transverse mode, one line at a time."""
    from .yee_modes import _complex
    from .rcwa import _pairs
    sites = np.asarray(directions,float)
    weights = np.asarray([_real(w) for w in weights_sr])
    profile = _complex(mode)
    if (not source.strip() or sites.shape!=(len(weights),3) or profile.shape!=sites.shape
            or weights.sum()>4*np.pi+1e-10
            or not np.all(abs(np.linalg.norm(sites,axis=1)-1)<1e-12)
            or not np.all(abs((profile*sites).sum(1))<=1e-12*np.linalg.norm(profile,axis=1))):
        raise ValueError("supply unit directions, transverse Cartesian mode, provenance and sr weights")
    norm = float(weights@np.sum(abs(profile)**2,axis=1))
    if not 0<norm<float("inf"):
        raise ValueError("finite nonzero mode required")
    adjoint = weights[:,None]*profile.conj()/np.sqrt(norm)
    records = []
    for i,path,m in _checkpoints(Path(directory)):
        original = m["original"]
        prior = m["restart"]
        for j,step in enumerate(m["history"]):
            for line,p in enumerate(step["ledger"]["lines"]):
                def project(level):
                    a = motion.angles(path,j,line,directions,level=level)
                    amp = np.sum(adjoint*_complex(a["amplitudes_sqrt_W_sr"]))
                    return dict(wavelength_nm=a["wavelength_nm"],
                                amplitude_sqrt_W=_pairs(amp),power_W=float(abs(amp)**2),
                                sampled_W=float(weights@a["power_W_sr"]))
                fine,coarse = project("fine"),project("coarse")
                outgoing = p["positive_z_W"]+p["negative_z_W"]
                records.append(dict(pair=i,half=j,line=line,duration_s=step["duration_s"],
                                    fine=fine,coarse=coarse,outgoing_W=outgoing,
                                    excess_W=max(0.,fine["sampled_W"]-outgoing)))
    if not records:
        raise ValueError("no archived fields")
    excess = any(r["excess_W"]>0 for r in records)
    return dict(status="unresolved_gain" if excess else "sampled",records=records,
                source=source,complete=prior["segment"]==len(original["intervals"]),
                sampled_mode_J=sum(r["duration_s"]*r["fine"]["power_W"] for r in records),
                angular_refinement_verified=False)


def example():
    job = motion.example()
    for law in job["laws"]:
        k = law.pop("k_W_mK")
        law["tensor_W_mK"] = [[k,.3*k,0],[.3*k,k,.2*k],[0,.2*k,1.5*k]]
    for r in job["intervals"]:
        r["bath"]["film_W_m2K"] = 1e8
    job.update(physics_source="OS Physics 16165e48c177889d799c9574dc83cb5779d1b6f4",
               tolerance_K=.02,max_depth=5)
    del job["initial_K"]
    job["initial_node_K"] = [300.]*len(nodes_nm(**job))
    return job


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
