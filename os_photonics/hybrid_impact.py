"""Inertial normal carriage with compliant guide stops and advected mixtures."""
from copy import deepcopy
import math

from . import hybrid_dynamic as dyn
from .hybrid_facet import np
from .hybrid_slide import reaction, Unresolved


def _advance(h,m,k,c,x,v,F,law):
    """Midpoint inertia, load, suspension and discrete contact work gradient."""
    from scipy.optimize import brentq
    if not all(map(math.isfinite,(h,m,k,c,x,v,F))) or min(h,m)<=0 or min(k,c)<0:
        raise ValueError("positive duration and mass, nonnegative spring and damping")
    A = 2*m/h+c+k*h/2
    rhs = F-k*x+2*m*v/h
    def residual(u):
        return A*u-rhs+law(u*h)[0]
    speed = -residual(0.)/A
    if speed:
        lo,hi = sorted((0.,2*speed))
        if residual(lo)>0 or residual(hi)<0:
            raise Unresolved("contact velocity bracket")
        u = brentq(residual,lo,hi,xtol=abs(speed)*1e-14)
    else:
        u = 0.
    dx = h*u
    w = 2*u-v
    load,detail = law(dx)
    kinetic = m*(w-v)*u
    elastic = k*dx*(x+dx/2)
    drag = c*u*dx
    return dict(x_m=x+dx,velocity_m_s=w,dx_m=dx,force_N=F,contact_N=-load,
                kinetic_change_J=kinetic,spring_change_J=elastic,drive_work_J=F*dx,
                damper_J=drag,balance_J=F*dx-kinetic-elastic-drag-load*dx,**detail)


def impact(*,free_gap_m,compliance_m_N,gap_slopes,loss_s_m,tolerance_m,duration_s,
           mass_kg,spring_N_m,damping_Ns_m,x_m,velocity_m_s,force_N):
    """One scalar mount mode, P1 dual reactions, compression-only viscous loss."""
    g,C,a = (np.asarray(v,float) for v in (free_gap_m,compliance_m_N,gap_slopes))
    n = len(g)
    C = C.reshape(n,n)
    if (a.shape!=g.shape or g.shape!=(n,) or not 0<=loss_s_m<math.inf
            or not 0<=tolerance_m<math.inf or not all(np.isfinite(v).all() for v in (g,C,a))
            or n and (not np.allclose(C,C.T,rtol=1e-9,atol=np.max(abs(C))*1e-12)
                      or np.linalg.eigvalsh(C)[0]<-np.max(abs(C))*1e-10)):
        raise ValueError("finite gaps, slopes, symmetric PSD compliance and nonnegative loss")
    def state(dx):
        return reaction(C,g+a*dx,tolerance_m)
    start = state(0.)
    E = float(start@C@start)/2
    def law(dx):
        end = state(dx)
        mean = (start+4*state(dx/2)+end)/6
        change = float((end-start)@C@(end+start))/2
        # Avoid division by tiny differences of nearly equal energies.
        slope = (-float(a@mean) if not n or max(abs(dx*a))<=1e-12*max(abs(g))
                 else change/dx)
        damping = loss_s_m*mean*np.maximum(0.,-a*dx/duration_s)
        heat = damping*(-a*dx)
        return slope-float(a@damping),dict(start_J=E,contact_change_J=change,
            compression_N=end.tolist(),mean_N=mean.tolist(),node_loss_J=heat.tolist(),
            impact_J=float(heat.sum()),gradient_error_J=slope*dx-change)
    return _advance(duration_s,mass_kg,spring_N_m,damping_Ns_m,x_m,velocity_m_s,force_N,law)


def shear(*,limit_N,stiffness_N_m,extension_m,duration_s,mass_kg,spring_N_m,
          damping_Ns_m,x_m,velocity_m_s,force_N):
    """Parallel spring-sliders, in generalized stroke coordinates."""
    if not len(limit_N)==len(stiffness_N_m)==len(extension_m) or any(
            not (0<=L<math.inf and 0<K<math.inf and math.isfinite(e))
            for L,K,e in zip(limit_N,stiffness_N_m,extension_m)):
        raise ValueError("one positive tangential stiffness and nonnegative limit per stop")
    def law(dx):
        load = change = 0.
        loss,extensions = [],[]
        for L,K,e in zip(limit_N,stiffness_N_m,extension_m):
            bound = L/K
            b = min(bound,max(-bound,e))
            z = min(bound,max(-bound,b+dx))
            # At a lower normal load, release previously stored excess energy.
            release = .5*K*(abs(e)-abs(b))*(abs(e)+abs(b))
            slip = max(0.,abs(dx)-abs(z-b)) if abs(z)==bound else 0.
            loss.append(release+L*slip)
            extensions.append(z)
            change += .5*K*(z-e)*(z+e)
            fraction = slip/abs(dx) if dx else 0.
            load += K*((b+z)/2*(1-fraction)+z*fraction)
        return load,dict(extension_m=extensions,stop_loss_J=loss,friction_J=sum(loss),
                         contact_change_J=change,gradient_error_J=load*dx-change-sum(loss))
    return _advance(duration_s,mass_kg,spring_N_m,damping_Ns_m,x_m,velocity_m_s,force_N,law)


def transport(*,grid,displacement_m,temperature_K,materials,inlet_K):
    """Translate volume and CT of each constituent before local equilibration."""
    nx,ny,nz = grid["shape"]
    dx,dy,dz = grid["spacing_m"]
    N = nx*ny*nz
    shape = nz,ny,nx
    T,D = (np.asarray(v,float) for v in (temperature_K,displacement_m))
    fractions = np.asarray([m["fraction"] for m in materials],float)
    inlet = np.asarray([m["inlet_fraction"] for m in materials],float)
    cv,k = (np.asarray([m[key] for m in materials],float)
            for key in ("capacity_J_m3K","k_W_mK"))
    if (not materials or fractions.shape!=(len(materials),N) or D.shape!=(nz,2)
            or T.shape!=(N,) or not 0<inlet_K<math.inf or min(T)<=0 or min(cv)<=0
            or min(k)<=0 or min(dx,dy,dz)<=0 or fractions.min()<0 or min(inlet)<0
            or not all(np.isfinite(v).all() for v in (fractions,inlet,T,D,cv,k))
            or not np.allclose(fractions.sum(axis=0),1,rtol=0,atol=1e-12)
            or abs(inlet.sum()-1)>1e-12):
        raise ValueError("positive thermal properties, finite shifts, unit volume fractions")
    def overlap(n,s):
        j = np.arange(n)
        return np.maximum(0.,1-abs((j[:,None]-j)-s))
    moved,ledger = [],[]
    CT = np.zeros(N)
    for m,f,p,c in zip(materials,fractions,inlet,cv*dx*dy*dz):
        new,energy = np.empty(shape),np.empty(shape)
        incoming = outgoing = 0.
        for i,((x,y),a,b) in enumerate(zip(D,f.reshape(shape),(f*T).reshape(shape))):
            X,Y = overlap(nx,x/dx),overlap(ny,y/dy)
            entering = p*np.maximum(0.,1-np.outer(Y.sum(axis=1),X.sum(axis=1)))
            leaving = np.maximum(0.,1-np.outer(Y.sum(axis=0),X.sum(axis=0)))
            new[i] = Y@a@X.T+entering
            energy[i] = c*(Y@b@X.T+entering*inlet_K)
            incoming += float(c*entering.sum()*inlet_K)
            outgoing += float(c*(leaving*b).sum())
        CT += energy.ravel()
        moved.append(dict(m,fraction=new.ravel().tolist()))
        change = float(energy.sum()-c*(f@T))
        ledger.append(dict(inlet_J=incoming,unmapped_J=outgoing,change_J=change,
                           balance_J=incoming-outgoing-change))
    volume = np.asarray([m["fraction"] for m in moved])
    C = (cv@volume)*dx*dy*dz
    return dict(materials=moved,ledger=ledger,capacity_J_K=C.tolist(),k_W_mK=(k@volume).tolist(),
                temperature_K=(CT/C).tolist(),**{key:sum(v[key] for v in ledger) for key in ledger[0]})


def _ports(step,previous):
    """Compare physical native counts while keeping only identified cold waves."""
    old = {p["frequency_Hz"]:p for p in previous}
    by_hz = {p["frequency_Hz"]:p for p in step["ports"]}
    rows = []
    for line in step["receiver"]["lines"]:
        hz = line["frequency_Hz"]
        counts = by_hz[hz]["native_counts"]
        before = old.get(hz,{}).get("native_counts")
        rows.append(dict(frequency_Hz=hz,native_counts=counts,
            count_delta=[a-b for a,b in zip(counts,before)] if before else None,
            incident_W=line["incident_power"],retained_W=sum(line["outgoing_power"]),
            other_guided_W=sum(line["other_guided_W"].values()),
            net_escape_W=sum(line["radiation_W"].values()),
            absorbed_W=sum(line["absorbed_W"])+sum(line["lead_absorbed_W"].values()),
            balance_W=line["balance_W"]))
    return rows


def _heat(grid,stops,states,normal,tangent):
    nx,ny,nz = grid["shape"]
    x,y,_ = grid["origin_m"]
    dx,dy,_ = grid["spacing_m"]
    cells = np.zeros(nx*ny*nz)
    loss = iter(normal["node_loss_J"])
    mean = iter(normal["mean_N"])
    missing = 0.
    for spec,stop,work in zip(stops,states,tangent["stop_loss_J"]):
        nodes = stop["nodes"]
        forces = [next(mean) for node in nodes]
        total = sum(forces)
        if not total:
            missing += work
        for node,f in zip(nodes,forces):
            amount = next(loss)+(work*f/total if total else 0.)
            a,b = node["xy_m"]
            j,k = math.floor((a-x)/dx),math.floor((b-y)/dy)
            if not (0<=j<nx and 0<=k<ny):
                missing += amount
            else:
                for level in (spec["face"]-1,spec["face"]):
                    cells[j+nx*(k+ny*level)] += amount/2
    return cells,missing


def solve(*,normal_mount,tangential,materials,intervals,carriage,initial_K,_distributed=None,**case):
    """Reload optics and P1 flexibility on accepted states, with right-continuous tuning."""
    try:
        from os_physics import solve as evolve
        import shapely
        import scipy
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    cfg = deepcopy(case["settings"])
    case["settings"] = cfg
    shared = cfg["lead_mechanics"]["shared"]
    from .hybrid_local import partition
    refined = partition(**{k:case[k] for k in ("band","receiver","settings","axial_slices","lead_slices")})
    stops = refined["settings"]["lead_mechanics"]["shared"]["stops"]
    grid = refined["settings"]["target"]
    levels = [s["face"] for s in stops]
    axes = np.asarray(carriage["block_axes"],float)
    params = dict(normal_mount)
    if _distributed:
        from . import hybrid_inertia as chain
        tolerance,threshold = _distributed
        history = {}
        n = len(stops)+1
        cells_z = params.pop("cells")
        slope = np.asarray(params.pop("force_N_K"),float)
        neutral = params.pop("neutral_K")
        if (len(cells_z)!=n or any(type(j)!=int or not 0<=j<len(initial_K) for j in cells_z)
                or slope.shape!=(n,) or not np.isfinite(slope).all() or not 0<neutral<math.inf
                or not 0<carriage["neutral_K"]<math.inf or any(
                    np.shape(i["normal_N"])!=(n,) for i in intervals)):
            raise ValueError("one force, slope and thermal cell per guide block")
        z = np.asarray(params["x_m"],float)
    else:
        z = np.asarray(params.pop("block_axes"),float)
    tang = {k:carriage[k] for k in ("mass_kg","spring_N_m","damping_Ns_m","x_m","velocity_m_s")}
    spring = dict(tangential)
    if (not intervals or z.shape!=(len(stops)+1,) or not np.isfinite(z).all()
            or any(set(i)!={"duration_s","faces","force_N","normal_N","lead_delta_n"}
                   or not 0<i["duration_s"]<math.inf for i in intervals)):
        raise ValueError("one normal axis per block and positive loaded intervals")
    planes = axes[np.searchsorted(levels,np.arange(grid["shape"][2]),side="right")]
    inlet = carriage["inlet_K"]
    data = transport(grid=grid,displacement_m=planes*0,temperature_K=initial_K,
                     materials=materials,inlet_K=inlet)
    t = 0.
    out = dict(status="computed",steps=[],rejected=[],physics_source=case["physics_source"])
    pending = []
    for i,item in enumerate(intervals):
        pending.append((math.fsum(q["duration_s"] for q in intervals[:i+1]),i,0))
    pending.reverse()
    previous = []
    predicted = None
    while True:
        item = intervals[pending[-1][1]] if pending else intervals[-1]
        T = data["temperature_K"]
        shared.update(block_z_m=params["x_m"] if _distributed else (z*params["x_m"]).tolist(),lead_delta_n=item["lead_delta_n"])
        inputs = [{k:item[k] for k in ("duration_s","force_N","faces")}]
        result = dyn.solve(**case,intervals=inputs,carriage=dict(carriage,**tang),
            initial_K=T,capacity_J_K=data["capacity_J_K"],_observe_only=True)
        if result["status"]!="computed":
            out.update({k:v for k,v in result.items() if k not in ("steps","rejected")})
            return dict(out,attempt_s=t)
        step, = result["steps"]
        step.update(time_s=t,normal_mount=dict(params),lead_delta_n=item["lead_delta_n"],
                    port_power=_ports(step,previous),capacity_J_K=data["capacity_J_K"],
                    k_W_mK=data["k_W_mK"],extension_m=spring["extension_m"])
        out["steps"].append(step)
        if _distributed:
            history = chain._track(step,history,threshold)
        previous = step["ports"]
        solid = step["returned"]["shared_solid"]
        states = solid["stops"]
        nodes = [v for s in states for v in s["nodes"]]
        contact = dict(free_gap_m=[v["free_gap_m"] for v in nodes],
            compliance_m_N=solid["compliance_m_N"],tolerance_m=shared["tolerance_m"],
            gap_slopes=[a for a,s in zip(np.diff(z),states) for v in s["nodes"]])
        if _distributed:
            contact["gap_slopes"] = [a for a,s in zip(np.diff(np.eye(n),axis=0),states)
                                     for v in s["nodes"]]
        force = np.asarray([v["compression_N"] for v in nodes])
        compliance = np.asarray(contact["compliance_m_N"]).reshape(len(force),len(force))
        potential = float(force@compliance@force)/2
        step.update(contact_potential_J=potential,
                    reload_change_J=None if predicted is None else potential-predicted)
        if not pending:
            return out
        while True:
            end,i,depth = pending.pop()
            h = end-t
            if h<=0:
                return dict(out,status="unresolved_time")
            try:
                if _distributed:
                    bias = slope*(np.asarray(T)[cells_z]-neutral)
                    normal = chain.advance(**contact,**params,force_N=bias+item["normal_N"],duration_s=h)
                    speed = max(map(abs,params["velocity_m_s"]+normal["velocity_m_s"]))
                else:
                    normal = impact(**contact,**params,force_N=item["normal_N"],duration_s=h)
                    speed = max(abs(z))*max(abs(params["velocity_m_s"]),abs(normal["velocity_m_s"]))
            except Unresolved as exc:
                return dict(out,status="unresolved_contact",reason=str(exc))
            pressure = iter(normal["mean_N"])
            limits = [mu*math.dist(axes[j],axes[j+1])*sum(next(pressure) for v in s["nodes"])
                      for j,(mu,s) in enumerate(zip(carriage["friction"],states))]
            force = item["force_N"]+carriage["force_N_K"]*(T[carriage["cell"]]-carriage["neutral_K"])
            tangent = shear(**spring,**tang,force_N=force,duration_s=h,limit_N=limits)
            stroke = h*1e9*math.hypot(
                speed,
                max(np.linalg.norm(axes,axis=1))*max(abs(tang["velocity_m_s"]),abs(tangent["velocity_m_s"])))
            change = None
            if h<=case["max_dt_s"] and stroke<=case["max_move_nm"]:
                cells,missing = _heat(grid,stops,states,normal,tangent)
                heat = step["mapping"]["covered_heat_W"]+cells/h
                if _distributed:
                    reciprocal = np.zeros(len(T))
                    np.add.at(reciprocal,cells_z,-slope*np.asarray(T)[cells_z]*normal["dx_m"])
                    j = carriage["cell"]
                    reciprocal[j] -= carriage["force_N_K"]*T[j]*tangent["dx_m"]
                    drive = float(bias@normal["dx_m"]+(force-item["force_N"])*tangent["dx_m"])
                    heat += reciprocal/h
                net = dyn.track.network(grid=grid,k_W_mK=data["k_W_mK"],stops=stops,
                                        local_stops=states,faces=item["faces"])
                thermal = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                    times_s=[0,h],power_W=heat.tolist(),capacity_J_K=data["capacity_J_K"],
                    links=net["links"],convection=net["convection"]))
                moved = transport(grid=grid,displacement_m=planes*tangent["dx_m"],
                    temperature_K=thermal["temperature_K"],materials=data["materials"],inlet_K=inlet)
                change = max(abs(a-b) for values in (thermal,moved)
                             for a,b in zip(T,values["temperature_K"]))
            if _distributed and change is not None and change<=case["max_step_K"]:
                predicted_z = normal["start_J"]+normal["contact_change_J"]
                offsets = np.asarray(case["offsets_nm"])+axes*tangent["x_m"]*1e9
                try:
                    reload = chain._reload(refined,offsets,normal["x_m"],T,moved,predicted_z,tolerance)
                except Unresolved as exc:
                    return dict(out,status="unresolved_contact",reason=str(exc))
                change = max(change,max(abs(a-b) for a,b in zip(T,reload["temperature_K"])))
            if change is not None and change<=case["max_step_K"]:
                break
            out["rejected"].append(dict(bracket_s=[t,end],stroke_nm=stroke,change_K=change))
            if depth>=case["max_halvings"]:
                return dict(out,status="unresolved_step")
            pending.extend([(end,i,depth+1),(t+h/2,i,depth+1)])
        step.update(duration_s=h,normal=normal,motion=tangent,network=net,thermal=thermal,
                    transport=moved,contact_cell_J=cells.tolist(),unmapped_contact_J=missing,
                    power_W=heat.tolist(),limit_N=limits)
        for settings,state in ((params,normal),(tang,tangent)):
            settings.update(x_m=state["x_m"],velocity_m_s=state["velocity_m_s"])
        spring.update(extension_m=tangent["extension_m"])
        predicted = normal["start_J"]+normal["contact_change_J"]
        if _distributed:
            step.update(reload=reload,ledger=chain._ledger(step,normal,tangent,thermal,moved,
                        reload,reciprocal,drive,missing,h))
            moved = dict(moved,temperature_K=reload["temperature_K"])
        t,data = end,moved


def example():
    case = dyn.example()
    case.pop("capacity_J_K")
    faces = case["intervals"][0]["faces"]
    fraction = [.25,.75]*22
    case.update(physics_source="OS Physics 0ceacafe2468f0dd710f88d9a0ab3d8e25fa85cb",
        materials=[dict(fraction=fraction,capacity_J_m3K=1e6,k_W_mK=1.,inlet_fraction=.5),
                   dict(fraction=[1-v for v in fraction],capacity_J_m3K=1.5e6,k_W_mK=2.,inlet_fraction=.5)],
        normal_mount=dict(block_axes=[0.,1.,0.],x_m=-.12e-9,velocity_m_s=.45,mass_kg=2e-15,
                          spring_N_m=30.,damping_Ns_m=1e-8,loss_s_m=.7),
        tangential=dict(stiffness_N_m=[1000.,700.],extension_m=[0.,0.]),
        intervals=[dict(duration_s=.45e-9,faces=faces,normal_N=0.,force_N=2e-7,
                        lead_delta_n=dict(left=value,right=0.)) for value in (0.,-.78)])
    return case


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
