"""Causal external power waves, finite Yee bodies and material P1 heat."""
import json
import math
from pathlib import Path
import sys

from . import patch_conjugate as p1, patch_return as ports, patch_motion
from .rcwa import _real, _pairs, np
from . import open3d, yee_stack
from .yee_modes import _complex


def _prepare(job,link=None):
    dt = _real(job["step_s"])
    if link is not None:
        link.prepare(job,dt/2)
    elif type(job["delay_steps"])!=int or job["delay_steps"]<1:
        raise ValueError("positive integer delay_steps required")
    lines = job["case"]["lines"]
    for line in lines:
        ext = line["external"]
        if set(ext)!={"modes","return_matrix","phase_rad"}:
            raise ValueError("give modes, coupler and propagation phase, with drives per interval")
        _real(ext["phase_rad"],False)
    for row in job["intervals"]:
        if (set(row)!={"steps","drives_sqrt_W","bath"} or type(row["steps"])!=int
                or row["steps"]<1 or len(row["drives_sqrt_W"])!=len(lines)):
            raise ValueError("give integer steps and one drive vector per line")
        for d,line in zip(row["drives_sqrt_W"],lines):
            if _complex(d).shape!=(len(line["external"]["modes"]),):
                raise ValueError("drive size must match the mode count")
        row.update(power_scales=[1.]*len(lines),duration_s=dt*row["steps"])
    # Fixed clock. Keep the inherited validation and pair file layout.
    job["max_depth"] = 0
    return p1._prepare(job)


def _drive(row,arrivals,cached=None):
    def evaluate(i,line,h,parts,keys,edges,nodes,rtol):
        ext = line["external"]
        if cached is None:
            banks = [ports._bank(line,h,parts,keys,edges,n) for n in (nodes,2*nodes)]
        else:
            banks = [cached[i][k]["bank"] for k in ("coarse","fine")]
        phase = np.exp(1j*ext["phase_rad"])
        waves = ([phase*_complex(z[i]) for z in arrivals] if arrivals else
                 [np.zeros(len(ext["modes"]),complex)]*2)
        return ports._evaluate(banks,edges,row["drives_sqrt_W"][i],ext["return_matrix"],rtol,waves)
    return evaluate


def _flight(queue,step,count):
    fine = [r["ports"]["outgoing_sqrt_W"] for r in step["ledger"]["lines"]]
    return (queue+[[step["coarse_outgoing_sqrt_W"],fine]])[-count:]


def _energy(history,queue,dt,link=None):
    def integral(k):
        return math.fsum(dt*r[k] for step in history for r in step["ledger"]["lines"])
    def thermal(k):
        return math.fsum(step["ledger"][k] for step in history)
    e = {k+"_J":integral(k+"_W") for k in
         ("source","reflected","negative_z","positive_z","mapped","omitted","balance","flight_change")}
    e.update(stored_J=thermal("stored_J"),environment_J=thermal("environment_J"),
             thermal_residual_J=thermal("imbalance_J"))
    if link is not None:
        e.update(link.energy(queue,dt))
    else:
        e["in_flight_J"] = math.fsum(dt*float(np.sum(abs(_complex(x))**2))
                                    for _,fine in queue for x in fine)
    e["residual_J"] = e["source_J"]-math.fsum(e[k+"_J"] for k in
        ("reflected","negative_z","positive_z","omitted","stored","environment","in_flight"))-e.get("dispersive_J",0.)
    return e


def _run(job,directory=None,pairs=None,initial=None,link=None):
    if pairs is not None and (type(pairs)!=int or pairs<1):
        raise ValueError("pairs must be a positive integer")
    job = json.loads(json.dumps(job,allow_nan=False))
    mesh = _prepare(job,link)
    extract = getattr(link,"extract",None)
    _,cold,tets,ids = mesh
    valid = np.array([job["laws"][i]["valid_K"] for i in ids])
    def inside(T):
        return bool(((T[tets]>=valid[:,0,None])&(T[tets]<=valid[:,1,None])).all())
    dt = job["step_s"]/2
    count = job["delay_steps"]*2 if link is None else None
    state = dict(segment=0,tick=0,depth=0,node_K=[_real(t) for t in job["initial_node_K"]],
                 flight=[] if link is None else link.empty())
    if len(state["node_K"])!=len(cold):
        raise ValueError("one initial temperature per node")
    history,attempts = [],[]
    def advance(segment,tick,queue,a,b,after=None):
        tick += 1
        if tick==job["intervals"][segment]["steps"]:
            segment,tick = segment+1,0
        return dict(segment=segment,tick=tick,depth=0,node_K=b["end_K"],
                    flight=(_flight(_flight(queue,a,count),b,count) if link is None else
                            link.advance(queue,a,b)) if after is None else after)
    if directory is not None:
        for _,_,m in p1._checkpoints(directory,job):
            a,b = m["history"]
            state = advance(state["segment"],state["tick"],state["flight"],a,b)
            if state!=m["restart"]:
                raise ValueError("clock or delay queue mismatch")
            history.extend([a,b])
            attempts.extend(m["attempts"])
    def report(status,**extra):
        sampling = dict(pitch_nm=job["case"]["pitch_nm"],window=job.get("window"),
                        half_step_s=dt)
        if link is None:
            sampling["delay_s"] = count*dt
        else:
            sampling["paths"] = link.paths
        return dict(status=status,state=state,history=history,attempts=attempts,
                    energy=_energy(history,state["flight"],dt,link),sampling=sampling,
                    grid_refinement_verified=False,temporal_refinement_verified=False,**extra)
    while state["segment"]<len(job["intervals"]):
        s,tick,queue = state["segment"],state["tick"],state["flight"]
        row = job["intervals"][s]
        T = np.asarray(state["node_K"])
        if not inside(T):
            return report("outside_temperature_range")
        if link is None:
            early,late = queue[:2] if len(queue)==count else (None,None)
        else:
            early,late = link.arrivals(queue)
        def sample(temp,drive):
            first,evolve,fields = p1._freeze(mesh,job,s,temp,external=drive,extract=extract)
            if link is not None:
                link.receive(first,fields,tets)
            first["coarse_outgoing_sqrt_W"] = [
                r["coarse"]["ports"]["outgoing_sqrt_W"] for r in fields[1]]
            return first,evolve,fields
        first,evolve,fields = sample(T,_drive(row,early,initial))
        initial = None
        if first["status"]!="computed":
            return report(first["status"],failed=first)
        mid,a = evolve(dt)
        if not inside(mid):
            return report("outside_temperature_range",failed=a)
        if extract is not None:
            # Temperature-dependent paths can only predict the next arrival
            # after advancing the external state with the actual launch.
            halfway = link.forward(queue,a)
            if a["status"]!="computed":
                return report(a["status"],failed=a)
            late = link.arrivals(halfway)[0]
        second,finish,other = sample(mid,_drive(row,late))
        if second["status"]!="computed":
            return report(second["status"],failed=second)
        end,b = finish(dt)
        if not inside(end):
            return report("outside_temperature_range",failed=b)
        if extract is not None:
            after = link.forward(halfway,b)
            if b["status"]!="computed":
                return report(b["status"],failed=b)
        # Freeze geometry, indices and conduction for a full pair. The
        # predictor must still see the actual second delayed waveform.
        if early==late:
            full,_ = evolve(2*dt)
        else:
            _,predict,_ = p1._freeze(mesh,job,s,T,external=_drive(row,late,fields[1]),extract=extract,
                                     thermal_start=mid)
            full,_ = predict(dt)
        trial = dict(segment=s,tick=tick,depth=0,difference_K=float(abs(full-end).max()))
        attempts.append(trial)
        if trial["difference_K"]>job["tolerance_K"]:
            return report("unresolved_time",failed=trial)
        state = advance(s,tick,queue,a,b,after if extract is not None else None)
        if directory is not None:
            p1._save(directory/f"{len(history)//2:09}.zip",job,[a,b],[fields,other],state,[trial])
        history.extend([a,b])
        if pairs is not None:
            pairs -= 1
            if pairs==0 and state["segment"]<len(job["intervals"]):
                return report("paused")
    return report("computed")


def solve(**job):
    return _run(job)


def write(directory,*,pairs=None,**job):
    Path(directory).mkdir()
    return _run(job,Path(directory),pairs)


def resume(directory,*,pairs=None,**job):
    if not Path(directory).is_dir():
        raise FileNotFoundError(directory)
    return _run(job,Path(directory),pairs)


def redrive(directory,*,intervals,destination=None):
    """Reuse the archived cold optical columns, rebuilding the driven history."""
    checkpoint = next(p1._checkpoints(Path(directory)),None)
    if checkpoint is None or "delay_steps" not in checkpoint[2]["original"]:
        raise ValueError("a delayed external archive is required")
    _,path,m = checkpoint
    job = dict(m["original"],intervals=intervals)
    first = patch_motion.read(path,0)
    if destination is not None:
        destination = Path(destination)
        destination.mkdir()
    return _run(job,destination,initial=first["results"])


def probe(filename,index,line,*,cells):
    """Read an accepted half-step, sampling the total and scattered vacuum near fields."""
    data = patch_motion.read(filename,index,line=line)
    if "delay_steps" not in data["job"] and "paths" not in data["job"]:
        raise ValueError("delayed external archive required")
    occupied = {tuple(x) for x in data["cells"]}
    if not 1<=len(cells)<=128 or any(
            len(c)!=3 or any(type(i)!=int or abs(i)>32 for i in c) or tuple(c) in occupied
            for c in cells):
        raise ValueError("give 1..128 empty integer cells")
    h = data["job"]["case"]["pitch_nm"]
    row = data["lines"][0]
    t = 2*np.pi*h/row["wavelength_nm"]
    f = (h*1e-9)**2*t/(2*yee_stack.MU*yee_stack.C)
    source = {(tuple(p),axis):i for i,(p,axis) in enumerate(data["edges"])}
    xyz,axis = map(np.array,zip(*source))
    chi = np.zeros(len(source),complex)
    for part,value in zip(data["parts"],row["indices"]):
        for edge in open3d._edges(data["cells"][part["cell"]]):
            chi[source[edge]] += (complex(*value)**2-1)*part["volume_nm3"]/(4*h**3)
    targets = [e for cell in cells for e in open3d._edges(cell)]
    x,j = map(np.array,zip(*targets))
    radius = int(np.maximum(x.max(0)-xyz.min(0),xyz.max(0)-x.min(0)).max())//2
    if radius>open3d.FFT_WIDTH:
        raise ValueError("probe farther than 20 pitches from a source edge")

    def sample(r):
        n = r["bank"]["nodes"]
        _,q,scale,u = ports._basis(row["external"]["modes"],t,h,n)
        weights = (u@_complex(r["ports"]["incoming_sqrt_W"])).reshape(-1,3)*scale[:,None]
        incident = np.zeros(len(x),complex)
        for i in range(0,len(q),256):
            s = slice(i,i+256)
            incident += (np.exp(.5j*(x@q[s].T))*weights[s].T[j]).sum(1)
        incident *= 2j/f
        dipoles = chi*_complex(r["edge_E_V_m"])
        g = open3d._green(t,radius+2,n)
        scattered = np.concatenate([
            open3d._dyadic(t,xyz,axis,n,(x[s],j[s]),g)@dipoles
            for s in (slice(k,k+96) for k in range(0,len(x),96))])

        def report(edge):
            e,zh = open3d._center(edge,t)
            flux = np.cross(e,zh.conj()).real/(2*yee_stack.MU*yee_stack.C)
            return dict(E_V_m=_pairs(e),Z0H_V_m=_pairs(zh),flux_W_m2=flux.tolist())
        total = incident+scattered
        return dict(incident=report(incident),scattered=report(scattered),total=report(total),
                    edge_E_V_m=_pairs(total))

    coarse,fine = [sample(data["results"][0][k]) for k in ("coarse","fine")]
    delta = {k:float(abs(_complex(fine["total"][k])-_complex(coarse["total"][k])).max())
             for k in ("E_V_m","Z0H_V_m")}
    return dict(status="sampled",cells=cells,edges=targets,pitch_nm=h,origin_m=data["job"]["origin_m"],
                wavelength_nm=row["wavelength_nm"],coarse=coarse,fine=fine,max_change=delta,
                grid_refinement_verified=False)


def example():
    job = ports.example()
    del job["max_depth"]
    job.update(step_s=5e-10,delay_steps=2,
               physics_source="OS Physics a89b69d4d307524824dad1acfd6e9ee6ccf8e33d")
    for line,phase in zip(job["case"]["lines"],[.4,-.3]):
        ext = line["external"]
        del ext["drive_sqrt_W"]
        ext["phase_rad"] = phase
    for row,d in zip(job["intervals"],[[.01,0],[0,.006],[0,0]]):
        row.pop("power_scales")
        row.pop("duration_s")
        row.update(steps=2,drives_sqrt_W=[[d,[0,0]],[[0,0],d]])
    return job


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
