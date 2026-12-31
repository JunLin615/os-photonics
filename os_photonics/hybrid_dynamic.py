"""Inertial sliding guides with friction, heat transport and moving radiation loads."""
from copy import deepcopy
import math

from . import hybrid_track as track
from .hybrid_facet import np


def advance(*, x_m, velocity_m_s, duration_s, mass_kg, spring_N_m, damping_Ns_m,
            force_N, friction_limit_N):
    """Implicit midpoint with the set-valued Coulomb law at zero mean velocity."""
    m,k,c,h = mass_kg,spring_N_m,damping_Ns_m,duration_s
    x,v,F,L = x_m,velocity_m_s,force_N,friction_limit_N
    if not all(map(math.isfinite,(x,v,F,L,m,k,c,h))) or min(m,h)<=0 or min(k,c,L)<0:
        raise ValueError("positive mass and time, nonnegative stiffness, damping and friction")
    rhs = F-k*x+2*m*v/h
    friction = min(L,max(-L,rhs))
    u = (rhs-friction)/(2*m/h+c+h*k/2)
    # With a nonzero starting velocity the set-valued midpoint law alone
    # could reverse it without slip. Land on zero velocity and re-evaluate
    # static friction before advancing the unused time.
    arrest = v!=0 and (2*u-v)*v<=0
    if arrest:
        b = c*abs(v)/2+L-math.copysign(1,v)*(F-k*x)
        root = math.hypot(b,math.sqrt(k*m)*abs(v))
        h = min(h,2*m*abs(v)/(root+b) if b>=0 else 2*(root-b)/(k*abs(v)))
        u = v/2
        friction = math.copysign(L,v)
    dx = h*u
    w = 2*u-v
    kinetic = m*(w-v)*u
    elastic = k*dx*(x+dx/2)
    drag = c*u*dx
    loss = friction*dx
    return dict(duration_s=h,arrest=arrest,x_m=x+dx,velocity_m_s=w,dx_m=dx,force_N=F,friction_N=-friction,
                kinetic_change_J=kinetic,spring_change_J=elastic,drive_work_J=F*dx,
                damper_J=drag,friction_J=loss,
                balance_J=F*dx-kinetic-elastic-drag-loss)


def transport(*, grid, displacement_m, temperature_K, capacity_J_K, inlet_K):
    """Translate each uniform-capacity xy plane through an open bench window."""
    nx,ny,nz = grid["shape"]
    dx,dy,_ = grid["spacing_m"]
    T,C,D = (np.asarray(a,float) for a in (temperature_K,capacity_J_K,displacement_m))
    if (T.shape!=(nx*ny*nz,) or C.shape!=T.shape or D.shape!=(nz,2)
            or not all(np.isfinite(a).all() for a in (T,C,D))
            or min(T)<=0 or min(C)<=0 or not 0<inlet_K<math.inf):
        raise ValueError("finite displacement per slice and positive cell capacity and temperatures")
    def overlap(n,delta):
        j = np.arange(n)
        return np.maximum(0,1-abs((j[:,None]-j)-delta))
    new = np.empty_like(T).reshape(nz,ny,nx)
    ledger = []
    for i,((x,y),a,b) in enumerate(zip(D,T.reshape(new.shape),C.reshape(new.shape))):
        if not np.all(b==b[0,0]):
            raise ValueError("translation requires uniform heat capacity within each xy slice")
        X,Y = overlap(nx,x/dx),overlap(ny,y/dy)
        empty = 1-np.outer(Y.sum(axis=1),X.sum(axis=1))
        lost = 1-np.outer(Y.sum(axis=0),X.sum(axis=0))
        new[i] = Y@a@X.T+empty*inlet_K
        incoming = float((empty*b).sum()*inlet_K)
        outgoing = float((lost*a*b).sum())
        change = float(((new[i]-a)*b).sum())
        ledger.append(dict(inlet_J=incoming,unmapped_J=outgoing,change_J=change,
                           balance_J=incoming-outgoing-change))
    return dict(temperature_K=new.ravel().tolist(),slices=ledger,
                **{k:math.fsum(v[k] for v in ledger) for k in ledger[0]})


def _traction(grid,stops,states,factors,mu):
    # A lumped reaction is shared equally between the two contacting surfaces.
    nx,ny,nz = grid["shape"]
    dx,dy,_ = grid["spacing_m"]
    x,y,_ = grid["origin_m"]
    weights = [0.]*(nx*ny*nz)
    forces = []
    missing = 0.
    for i,(spec,state) in enumerate(zip(stops,states)):
        scale = math.dist(factors[i],factors[i+1])*mu[i]
        forces.append(0.)
        for node in state["nodes"]:
            force = scale*node["compression_N"]
            forces[-1] += force
            a,b = node["xy_m"]
            j,k = math.floor((a-x)/dx),math.floor((b-y)/dy)
            if not (0<=j<nx and 0<=k<ny):
                missing += force
                continue
            for level in (spec["face"]-1,spec["face"]):
                weights[j+nx*(k+ny*level)] += force/2
    return dict(limit_N=math.fsum(forces),stops_N=forces,cell_N=weights,unmapped_N=missing)


def solve(*,offsets_nm,carriage,edge_returns,distance_slopes,intervals,initial_K,
          capacity_J_K,max_step_K,max_move_nm,max_halvings,max_dt_s,_observe_only=False,**case):
    """Split dynamics and conservative advection after each exponential heat solve."""
    try:
        from os_physics import solve as evolve
        import scipy
        import shapely
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from .hybrid_local import partition
    cfg = partition(**{k:case[k] for k in ("band","receiver","settings","axial_slices","lead_slices")})["settings"]
    grid = cfg["target"]
    stops = cfg["lead_mechanics"]["shared"]["stops"]
    levels = [s["face"] for s in stops]
    base = np.asarray(offsets_nm,float)
    params = dict(carriage)
    factors = np.asarray(params.pop("block_axes"),float)
    mu = np.asarray(params.pop("friction"),float)
    x,v = params.pop("x_m"),params.pop("velocity_m_s")
    inlet = params.pop("inlet_K")
    cell,neutral,slope = (params.pop(key) for key in ("cell","neutral_K","force_N_K"))
    if (levels!=sorted(set(levels)) or not 0<min(levels)<=max(levels)<grid["shape"][2]
            or factors.shape!=base.shape or base.shape!=(len(stops)+1,2)
            or mu.shape!=(len(stops),) or min(mu)<0 or not np.isfinite(mu).all()
            or not np.isfinite(factors).all() or type(cell)!=int or not 0<=cell<len(initial_K)
            or len(distance_slopes)!=len(stops) or len(edge_returns)!=len(stops)
            or any(not 0<z<math.inf for z in (max_dt_s,max_move_nm,max_step_K))
            or not intervals or any(set(i)!={"duration_s","faces","force_N"} or
                                    not 0<i["duration_s"]<math.inf for i in intervals)):
        raise ValueError("check stop order, block axes, thermal cell, friction, intervals and limits")
    planes = factors[np.searchsorted(levels,np.arange(grid["shape"][2]),side="right")]
    out = dict(status="computed",physics_source=case["physics_source"],steps=[],rejected=[])
    t,T = 0.,initial_K

    def observe():
        loads = deepcopy(edge_returns)
        for load,rate in zip(loads,distance_slopes):
            if load is None:
                if rate is not None:
                    raise ValueError("distance slopes require an edge return")
                continue
            d,r = np.asarray(load["distance_nm"]),np.asarray(rate,float)
            if d.shape!=r.shape or not np.isfinite(r).all():
                raise ValueError("one finite slope per one-way distance")
            value = d+x*1e9*r
            if np.any(value<0):
                out.update(status="unresolved_distance",attempt_s=t)
                return
            load["distance_nm"] = value.tolist()
        offsets = (base+x*1e9*factors).tolist()
        snap = track.slide.solve(**case,intervals=[],_snapshot=True,offsets_nm=offsets,
            initial_K=T,capacity_J_K=capacity_J_K,max_step_K=max_step_K,
            max_halvings=max_halvings,edge_returns=loads)
        if snap["status"]!="computed":
            out.update(status=snap["status"],attempt_s=t,attempt=snap)
            report = snap.get("report") or (snap["steps"][-1]["returned"]["report"]
                                             if snap.get("steps") else None)
            if report:
                out["attempt_ports"] = track._ports(report)
            return
        step, = snap["steps"]
        report = step["returned"]["report"]
        traction = _traction(grid,stops,report["local_stops"],factors,mu)
        step.update(time_s=t,x_m=x,velocity_m_s=v,offsets_nm=offsets,traction=traction,
                    ports=track._ports(report),distances_nm=[a and a["distance_nm"] for a in loads])
        out["steps"].append(step)
        return step

    step = observe()
    if step is None or _observe_only:
        return out
    for interval in intervals:
        pending = [(t+interval["duration_s"],0)]
        while pending:
            end,depth = pending.pop()
            h = end-t
            if h<=0:
                return dict(out,status="unresolved_time")
            traction = step["traction"]
            force = interval["force_N"]+slope*(T[cell]-neutral)
            motion = advance(x_m=x,velocity_m_s=v,duration_s=h,force_N=force,
                             friction_limit_N=traction["limit_N"],**params)
            if motion["duration_s"]<h:
                stop = t+motion["duration_s"]
                if stop<=t:
                    return dict(out,status="unresolved_time",attempt_motion=motion)
                if stop<end:
                    pending.append((end,depth))
                end,h = stop,motion["duration_s"]
            dx = abs(motion["dx_m"])
            stroke = max(np.linalg.norm(factors,axis=1))*max(abs(v),abs(motion["velocity_m_s"]))*h*1e9
            change = None
            if h<=max_dt_s and stroke<=max_move_nm:
                net = track.network(grid=grid,k_W_mK=cfg["thermal"]["k_W_mK"],stops=stops,
                    local_stops=step["returned"]["report"]["local_stops"],faces=interval["faces"])
                power = [a+b*dx/h for a,b in zip(step["mapping"]["covered_heat_W"],traction["cell_N"])]
                thermal = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                    times_s=[0,h],power_W=power,capacity_J_K=capacity_J_K,
                    links=net["links"],convection=net["convection"]))
                moved = transport(grid=grid,displacement_m=planes*motion["dx_m"],
                    temperature_K=thermal["temperature_K"],capacity_J_K=capacity_J_K,inlet_K=inlet)
                change = max(abs(a-b) for values in (thermal,moved)
                             for a,b in zip(T,values["temperature_K"]))
            if change is None or change>max_step_K:
                out["rejected"].append(dict(bracket_s=[t,end],stroke_nm=float(stroke),change_K=change))
                if depth>=max_halvings:
                    return dict(out,status="unresolved_step")
                pending.extend([(end,depth+1),(t+h/2,depth+1)])
                continue
            step.update(duration_s=h,motion=motion,network=net,thermal=thermal,transport=moved,
                        unmapped_friction_J=traction["unmapped_N"]*dx,power_W=power)
            t,x,v,T = end,motion["x_m"],motion["velocity_m_s"],moved["temperature_K"]
            step = observe()
            if step is None:
                return out
    return out


def example():
    case = track.example()
    case.pop("mount")
    case.pop("trajectory_nm")
    case.pop("event_tol_s")
    case["band"].update(frequencies_Hz=["330e12","250e12"],subspaces=[[2,2],[2,2]])
    case["receiver"]["lines"][0]["frequency_Hz"] = "250e12"
    case["receiver"]["lines"].append(dict(frequency_Hz="330e12",incident=[[0,0],[0,.002],[0,0],[0,0]]))
    for law in case["settings"]["lead_mechanics"]["shared"]["laws"]:
        if law:
            law["samples"][0][0] = 880
    case.update(physics_source="OS Physics 6a0a9ebf15e7bc1c10e32de021dfc7742ecc4526",
        offsets_nm=[[0,0],[55,0],[-32,0]],distance_slopes=[[1.]*16+[-1.]*16,None],
        carriage=dict(mass_kg=2e-16,spring_N_m=12.,damping_Ns_m=1e-8,x_m=0.,velocity_m_s=1.,
                      block_axes=[[0,0],[1,0],[0,0]],friction=[.08,.1],inlet_K=300.,
                      cell=0,neutral_K=300.,force_N_K=1e-9),max_dt_s=2.1e-9,
        intervals=[dict(case["intervals"][0],duration_s=4e-9,force_N=2e-7)])
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
