"""Moving P1 guide stops, bistable carriage and reciprocal vector feedback."""
import math
from . import hybrid_slide as slide
from .hybrid_facet import np
from .hybrid_wedge import network


def vector_load(ports,kc,*,matrix,distance_nm,angles_rad):
    """Paired standing angular waves feeding two external polarizations each."""
    n = len(ports)
    a = np.asarray(angles_rad,float)
    d = np.asarray(distance_nm,float)
    data = np.asarray(matrix,float)
    if (a.shape!=(n,) or d.shape!=(2*n,) or np.any(d<0) or data.shape!=(2*n,2*n,2)
            or not all(np.isfinite(v).all() for v in (a,d,data))):
        raise ValueError("supply one angle per channel and two distances and matrix rows per angle")
    # The radial H basis changes sign at the antipode. Real cosine/sine
    # combinations make ordinary transpose the reciprocal pairing.
    h = n//2
    if n%2 or not np.allclose(ports[h:],-ports[:h].conj(),atol=1e-10,rtol=1e-10):
        raise ValueError("unresolved antipodal H ports")
    q = math.sqrt(2)*np.vstack([ports[:h].real,ports[:h].imag])
    P = np.vstack([np.cos(a)[:,None]*q,np.sin(a)[:,None]*q])
    phase = np.exp(1j*kc*d)
    R = (data @ [1,1j])*phase*phase[:,None]
    if not np.allclose(R,R.T,atol=1e-13,rtol=0):
        raise ValueError("require reciprocal edge return")
    I = np.eye(2*n)
    w,U = np.linalg.eigh(I-R.conj().T@R)
    if min(w)<=1e-12:
        raise ValueError("require strictly contractive vector load")
    out = np.linalg.solve(I+R,P)
    escape = (U*np.sqrt(w)) @ (U.conj().T@out)
    return -2*P.T @ (R@out),escape


def equilibria(bias):
    """Stationary points of q^4/4 - q^2/2 - bias*q."""
    limit = 2/(3*math.sqrt(3))
    if abs(bias)<=limit:
        theta = math.acos(bias/limit)
        roots = sorted(2*math.cos((theta+math.tau*j)/3)/math.sqrt(3) for j in range(3))
        if abs(bias)==limit:
            roots = sorted([-math.copysign(1/math.sqrt(3),bias),math.copysign(2/math.sqrt(3),bias)])
    else:
        roots = [math.copysign(2*math.cosh(math.acosh(abs(bias)/limit)/3)/math.sqrt(3),bias)]
    return [dict(q=q,curvature=3*q*q-1,status="fold" if abs(3*q*q-1)<1e-12
                 else "stable" if 3*q*q>1 else "unstable") for q in roots]


def _mount(mount,T,branch,base):
    if mount is None:
        return base.tolist(),None
    index = mount["cell"]
    vector = np.asarray(mount["travel_nm"],float)
    if (branch not in (-1,1) or type(index)!=int or not 0<=index<len(T)
            or vector.shape!=base.shape or not np.isfinite(vector).all()):
        raise ValueError("require cell index, branch +/-1 and one stroke per block")
    bias = mount["bias_per_K"]*(T[index]-mount["neutral_K"])
    if not math.isfinite(bias):
        raise ValueError("nonfinite mount tilt")
    states = equilibria(bias)
    chosen = max((r for r in states if r["status"]=="stable"),key=lambda r:branch*r["q"])
    q = chosen["q"]
    return (base+q*vector).tolist(),dict(branch=1 if q>0 else -1,bias=bias,q=q,states=states)


def _feedback(report,r):
    # Both finite leads are present. Gap identifiers include the input lead.
    waves = {}
    for name,matrix in r.get("gap_ports",{}).items():
        layer = report["tables"][0]["parameters"]["layers"][int(name[3:])-1]
        spec = layer.get("edge_return")
        if not spec or "matrix" not in spec:
            continue
        index = layer["guide"]["n_clad"]
        if not isinstance(index,(int,float)):
            waves[name] = dict(status="unresolved_dispersive_reference")
            continue
        phase = np.exp(1j*math.tau*index/r["wavelength_nm"]*np.asarray(spec["distance_nm"]))
        R = (np.asarray(spec["matrix"])@[1,1j])*phase*phase[:,None]
        w,U = np.linalg.eigh(np.eye(len(R))-R.conj().T@R)
        escape = np.asarray(matrix)@[1,1j]
        outgoing = (U/np.sqrt(w)) @ (U.conj().T@escape)
        incoming = R@outgoing
        def pairs(v):
            return np.stack([v.real,v.imag],axis=-1).tolist()
        waves[name] = dict(status="computed",emitted=pairs(outgoing),returned=pairs(incoming))
    return waves


def _ports(report):
    result = []
    for r in report["samples"]:
        ports = r.get("native_ports",r.get("ports"))
        result.append(dict(frequency_Hz=r["frequency_Hz"],status=r["status"],
            native_counts=None if ports is None else [sum(p["side"]==s for p in ports)
                                                       for s in ("left","right")],
            retained=len(r.get("channels",[])),trial_counts=r.get("trial_counts"),
            edge_waves=_feedback(report,r),other_guided=r.get("other_guided"),
            escape_channels={k:len(v) for k,v in r.get("gap_ports",{}).items()}))
    return result


def _contact(solid):
    # Identify overlay vertices by their two supporting simplices. At
    # re-triangulation, distinguish replacement from opening or closure.
    return [sorted([dict(support=[i for i,w in enumerate(v["normal_weights"]) if abs(w)>1e-9],
                         closed=v["closed"]) for v in stop["nodes"]],key=lambda v:v["support"])
            for stop in solid["stops"]]


def _events(previous,current):
    events = []
    if previous["mount"] and previous["mount"]["branch"]!=current["mount"]["branch"]:
        events.append(dict(kind="snap"))
    for i,(x,y) in enumerate(zip(previous["contacts"],current["contacts"])):
        a,b = [{tuple(v["support"]):v["closed"] for v in group} for group in (x,y)]
        if a.keys()!=b.keys():
            events.append(dict(kind="remesh",stop=i))
        for key in sorted(a.keys()&b.keys()):
            if a[key]!=b[key]:
                events.append(dict(kind="closure" if b[key] else "opening",stop=i,support=key))
    return events


def solve(*,trajectory_nm,event_tol_s,max_move_nm,max_step_K,max_halvings,intervals,
          initial_K,capacity_J_K,mount=None,**case):
    """Piecewise linear trajectory with left-frozen heat, bisected at observed switches."""
    try:
        from os_physics import solve as evolve
        import scipy
        import shapely
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from .hybrid_local import partition
    knots = np.asarray(trajectory_nm,float)
    if (not intervals or knots.ndim!=3 or knots.shape[0]!=len(intervals)+1
            or knots.shape[2]!=2 or not np.isfinite(knots).all()
            or any(not 0<v<math.inf for v in (event_tol_s,max_move_nm,max_step_K))
            or type(max_halvings)!=int or max_halvings<0
            or any(set(s)!={"duration_s","faces"} or not 0<s["duration_s"]<math.inf for s in intervals)):
        raise ValueError("give positive time, displacement and temperature limits, knots and intervals")
    cfg = partition(**{k:case[k] for k in ("band","receiver","settings","axial_slices","lead_slices")})["settings"]
    out = dict(status="computed",steps=[],events=[],rejected=[],physics_source=case["physics_source"])
    def at(t,base,T,branch):
        offsets,state = _mount(mount,T,branch,base)
        snapshot = slide.solve(offsets_nm=offsets,initial_K=T,capacity_J_K=capacity_J_K,
                       intervals=[],_snapshot=True,max_step_K=max_step_K,max_halvings=max_halvings,**case)
        if snapshot["status"]!="computed":
            out.update(status=snapshot["status"],attempt_s=t,attempt=snapshot)
            report = snapshot.get("report") or (snapshot["steps"][-1]["returned"]["report"]
                                                  if snapshot.get("steps") else None)
            if report:
                out["attempt_ports"] = _ports(report)
            return
        step, = snapshot["steps"]
        step.update(time_s=t,offsets_nm=offsets,mount=state,
                    ports=_ports(step["returned"]["report"]),
                    contacts=_contact(step["returned"]["shared_solid"]))
        return step

    current = at(0.,knots[0],initial_K,mount["branch"] if mount else None)
    if current is None:
        return out
    out["steps"].append(current)
    for interval,left,right in zip(intervals,knots,knots[1:]):
        start = current["time_s"]
        end = start+interval["duration_s"]
        pending = [(end,0)]
        while pending:
            t,depth = pending.pop()
            a = current["time_s"]
            dt = t-a
            if dt<=0:
                return dict(out,status="unresolved_time",attempt_s=t)
            base = left+(right-left)*((t-start)/(end-start))
            T = current["temperature_K"]
            links = network(grid=cfg["target"],k_W_mK=cfg["thermal"]["k_W_mK"],
                local_stops=current["returned"]["report"]["local_stops"],
                stops=cfg["lead_mechanics"]["shared"]["stops"],faces=interval["faces"])
            thermal = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                times_s=[0,dt],power_W=current["mapping"]["covered_heat_W"],
                capacity_J_K=capacity_J_K,links=links["links"],convection=links["convection"]))
            new = thermal["temperature_K"]
            change = max(abs(x-y) for x,y in zip(T,new))
            branch = current["mount"]["branch"] if mount else None
            offsets,state = _mount(mount,new,branch,base)
            jump = state and state["branch"]!=branch
            move = max(math.dist(x,y) for x,y in zip(current["offsets_nm"],offsets))
            path = float(max(np.linalg.norm(right-left,axis=1))*dt/(end-start))
            reject = change>max_step_K or path>max_move_nm or (not jump and move>max_move_nm)
            events = []
            if not reject:
                future = at(t,base,new,branch)
                if future is None:
                    return out
                events = _events(current,future)
                reject = events and dt>event_tol_s
            if reject:
                out["rejected"].append(dict(bracket_s=[a,t],events=events,move_nm=move,change_K=change))
                if depth>=max_halvings:
                    return dict(out,status="unresolved_step")
                pending.extend([(t,depth+1),(a+dt/2,depth+1)])
                continue
            out["events"].extend(dict(e,bracket_s=[a,t]) for e in events)
            current.update(network=links,thermal=thermal,duration_s=dt,move_nm=move,change_K=change)
            current = future
            out["steps"].append(current)
    return out


def example():
    case = slide.example()
    case.pop("offsets_nm")
    case["physics_source"] = "OS Physics 16165e48c177889d799c9574dc83cb5779d1b6f4"
    params = case["band"]["parameters"]
    params.update(terms=4,scale_nm=[180,180])
    n = 16
    for layer in params["layers"][::2]:
        layer["continuous_orders"] = [12,n]
    R = [[[.25,.1] if i==j else [0.,0.] for j in range(2*n)] for i in range(2*n)]
    for i in range(n):
        j = n+(i+1)%n
        R[i][j],R[j][i] = [0.,.2],[0.,.2]
    case.update(trajectory_nm=[[[0,0],[55,0],[-32,0]],[[0,0],[85,0],[-32,0]]],
        edge_returns=[dict(angles_rad=[.3]*n,distance_nm=[250]*n+[175]*n,
                           matrix=R),None],
        mount=dict(branch=1,travel_nm=[[0,0],[3,0],[0,0]],cell=0,neutral_K=325,bias_per_K=.06),
        event_tol_s=1e-9,max_move_nm=16,max_halvings=7)
    return case


if __name__=="__main__":
    import sys
    import json
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
