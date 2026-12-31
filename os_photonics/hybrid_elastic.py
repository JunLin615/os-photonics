"""Elastic slice chains, moving fixtures and one-sample coherent guide feedback."""
from copy import deepcopy
import math
from . import hybrid_inertia as chain, hybrid_impact as imp, hybrid_track, hybrid_local
from .hybrid_facet import np
from .hybrid_slide import Unresolved


def advect(*,grid,materials,temperature_K,stroke_m,inlet_K,_momentum=None):
    """Conservative moving slab remap. Fractions are reference volumes per bench volume."""
    nx,ny,n = grid["shape"]
    dx,dy,dz = grid["spacing_m"]
    d = np.asarray(stroke_m,float)
    T = np.asarray(temperature_K,float).reshape(n,ny,nx)
    if (d.shape!=(n,3) or not np.isfinite(d).all() or min(dx,dy,dz)<=0 or
        not np.isfinite(T).all() or T.min()<=0 or not 0<inlet_K<math.inf or
        abs(sum(m["inlet_fraction"] for m in materials)-1)>1e-12):
        raise ValueError("positive temperatures, unit inlet composition, xyz per slice")
    # Face motion interpolated from the two adjoining planes.
    face = np.arange(n+1)+np.r_[d[0,2],(d[1:,2]+d[:-1,2])/2,d[-1,2]]/dz
    width = np.diff(face)
    if min(width)<=0:
        raise Unresolved("crossed axial faces")
    i = np.arange(n)[:,None]
    Z = np.maximum(0,np.minimum(i+1,face[1:])-np.maximum(i,face[:-1]))
    def overlap(count,s):
        j = np.arange(count)
        return np.maximum(0,1-abs((j[:,None]-j)-s))
    xy = [(overlap(nx,x/dx),overlap(ny,y/dy)) for x,y,z in d]
    def shift(a):
        return np.stack([Y@b@X.T for (X,Y),b in zip(xy,a)])
    gap = np.maximum(0,1-np.einsum("ij,jkl->ikl",Z,shift(np.ones_like(T))))
    remap = Z/width
    leaving = np.array([1-z*np.outer(Y.sum(0),X.sum(0)) for z,(X,Y) in zip(remap.sum(0),xy)])
    def move(a):
        return np.einsum("ij,jkl->ikl",remap,shift(a))
    C,E,k = np.zeros((3,n,ny,nx))
    result,ledger = [],[]
    for m in materials:
        f = np.asarray(m["fraction"],float).reshape(T.shape)
        p,c,b = (m[key] for key in ("inlet_fraction","capacity_J_m3K","k_W_mK"))
        if not (np.isfinite(f).all() and f.min()>=0 and 0<=p<=1 and
                0<c<math.inf and 0<b<math.inf):
            raise ValueError("finite nonnegative constituent amounts and positive properties")
        g = move(f)+p*gap
        cv = c*dx*dy*dz
        e = cv*(move(f*T)+p*gap*inlet_K)
        C += cv*g
        E += e
        k += b*g
        result.append(dict(m,fraction=g.ravel().tolist()))
        ledger.append(dict(inlet_J=float(cv*p*gap.sum()*inlet_K),
                           outlet_J=float(cv*(leaving*f*T).sum()),
                           change_J=float(e.sum()-cv*(f*T).sum())))
    if C.min()<=0:
        raise ValueError("empty cell")
    if _momentum is not None:
        _momentum.transfer(materials,move,gap,leaving)
    flow = sum(r["inlet_J"]-r["outlet_J"] for r in ledger)
    return dict(materials=result,temperature_K=(E/C).ravel().tolist(),ledger=ledger,
                capacity_J_K=C.ravel().tolist(),k_W_mK=k.ravel().tolist(),
                flow_J=flow,balance_J=flow-sum(r["change_J"] for r in ledger))


def _feedback(step,history,rho,threshold,cfg):
    from . import hybrid_heat, port_receiver
    report = step["returned"]["report"]
    drive = deepcopy(step["drive"])
    chain._track(step,history,threshold)
    rows = {r["frequency_Hz"]:r for r in report["samples"]}
    audits = []
    for line,record in zip(drive["lines"],step["receiver"]["lines"]):
        hz = record["frequency_Hz"]
        row = rows[hz]
        B = np.asarray(row["local_from_reference"])
        predicted = np.zeros(len(B),complex)
        unmatched = 0.
        for w in step["wave_history"]:
            if w["frequency_Hz"]==hz and "link" in w:
                mask = [v["side"]==w["side"] for v in row["native_ports"]]
                predicted[mask] = np.asarray(w["previous_in_current_sqrt_W"])@[1,1j]
                unmatched += w["unmatched_previous_W"]
        a = np.asarray(line["incident"])@[1,1j]
        p = B.T@predicted
        b = rho*p
        line["incident"] = chain._pairs(a+b)
        audits.append(dict(frequency_Hz=hz,return_sqrt_W=chain._pairs(b),
            lost_basis_W=unmatched,excluded_W=float(np.linalg.norm(predicted-B@p)**2),
            interference_W=float(2*np.vdot(a,b).real)))
        if not np.any(a+b):
            raise Unresolved("dark line after coherent cancellation")
    args = dict(report=report,heat_fraction=cfg["heat_fraction"],**drive)
    mapping = hybrid_heat.assemble(**args,target=cfg["target"],keep_weights=True,
                                   clad_weights=True,include_leads=True)
    step.update(drive=drive,feedback=audits,mapping=mapping,
                receiver=port_receiver.heat(**args)["receiver"])
    step["port_power"] = imp._ports(step,[])
    return chain._track(step,history,threshold)


def example():
    case = chain.example()
    for key in ("axial","tangential","distance_slopes","carriage","max_dt_s","max_move_nm"):
        del case[key]
    case.update(physics_source="OS Physics 36020b17e8504c69ea899087ecb98389385d1471",
        reflection=[.4,.2],inlet_K=300.,neutral_K=300.,mass_kg=[4e-16]*11,
        spring_N_m=[[50,60,300]]*10,clamp_N_m=[[60,60,100]]*11,
        force_N_K=[[0,0,1e-10]]*11,x_m=[[0,0,-.12e-9 if 3<=j<8 else 0] for j in range(11)],
        velocity_m_s=[[.12,0,.15] if j==5 else [0,0,0] for j in range(11)],
        fixture_m=[[0,0,0]]*11)
    for i,a in enumerate(case["intervals"]):
        del a["normal_N"],a["force_N"]
        a.update(duration_s=5e-11,fixture_m=[[.1e-9*(i+1),0,0] if j==4 else [0,0,0]
                                           for j in range(11)])
    return case


def solve(*,reflection,min_cosine,contact_tolerance_J,inlet_K,materials,initial_K,
          mass_kg,spring_N_m,clamp_N_m,fixture_m,x_m,velocity_m_s,neutral_K,
          force_N_K,offsets_nm,intervals,_flow=None,**case):
    """One snapshot per loaded interval plus the final endpoint."""
    try:
        from os_physics import solve as evolve
        import scipy
        import shapely
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    rho = complex(*reflection)
    if (not abs(rho)<=1 or not intervals or not 0<min_cosine<=1 or
        not 0<neutral_K<math.inf or not 0<contact_tolerance_J<math.inf or
        any(not 0<i["duration_s"]<math.inf for i in intervals) or
        "gauges" in case["receiver"]):
        raise ValueError("passive feedback, positive scales and direct port basis required")
    case["settings"] = deepcopy(case["settings"])
    refined = hybrid_local.partition(**{k:case[k] for k in
                                      ("band","receiver","settings","axial_slices","lead_slices")})
    cfg = refined["settings"]
    grid = cfg["target"]
    nx,ny,n = grid["shape"]
    stops = cfg["lead_mechanics"]["shared"]["stops"]
    cuts = [s["face"] for s in stops]
    parts = np.split(np.eye(n),cuts)
    P = np.stack([a.mean(0) for a in parts])
    def xyz(values,size=n):
        a = np.array(values,float)
        if a.shape!=(size,3) or not np.isfinite(a).all():
            raise ValueError("finite xyz vectors")
        return a
    x,v,f,C,b = map(xyz,(x_m,velocity_m_s,fixture_m,clamp_N_m,force_N_K))
    k = xyz(spring_N_m,n-1)
    if min(k.min(),C.min())<0 or np.shape(mass_kg)!=(n,):
        raise ValueError("nonnegative stiffness and one mass per plane")
    k[np.array(cuts,dtype=int)-1] = 0
    D = np.kron(np.diff(np.eye(n),axis=0),np.eye(3))
    K = D.T@(k.ravel()[:,None]*D)+np.diag(C.ravel())
    data = advect(grid=grid,materials=materials,temperature_K=initial_K,
                  stroke_m=x*0,inlet_K=inlet_K)
    history = {}
    t = 0.
    out = dict(status="computed",steps=[],physics_source=case["physics_source"])
    shared = case["settings"]["lead_mechanics"]["shared"]
    for j,item in enumerate([*intervals,intervals[-1]]):
        T = data["temperature_K"]
        def offsets(position):
            return np.asarray(offsets_nm)+1e9*(P@position[:,:2])
        shared.update(block_z_m=(P@x[:,2]).tolist(),lead_delta_n=item["lead_delta_n"])
        active = case
        if _flow:
            mass_kg,active = _flow.material_state(case,data,case["settings"]["target"])
            history,rho = _flow.arrival(j,item)
        snap = hybrid_track.slide.solve(**active,initial_K=T,capacity_J_K=data["capacity_J_K"],
            intervals=[],_snapshot=True,offsets_nm=offsets(x).tolist())
        if snap["status"]!="computed":
            return dict(out,status=snap["status"],attempt=snap,attempt_s=t)
        step, = snap["steps"]
        report = step["returned"]["report"]
        step.update(time_s=t,x_m=x.tolist(),velocity_m_s=v.tolist(),ports=hybrid_track._ports(report))
        try:
            history = _feedback(step,history,rho,min_cosine,cfg)
        except Unresolved as exc:
            return dict(out,status="unresolved_return",reason=str(exc))
        if _flow:
            _flow.launch(step,history,j==len(intervals))
        out["steps"].append(step)
        if j==len(intervals):
            return out
        solid = step["returned"]["shared_solid"]
        states = solid["stops"]
        nodes = [node for s in states for node in s["nodes"]]
        slopes = [np.outer(a,[0,0,1]).ravel() for a,s in zip(np.diff(P,axis=0),states)
                  for node in s["nodes"]]
        h = item["duration_s"]
        g = xyz(item["fixture_m"])
        temp = np.array(T).reshape(n,nx*ny)
        thermal = b*(temp.mean(1)[:,None]-neutral_K)
        try:
            motion = chain.advance(mass_kg=np.repeat(mass_kg,3),stiffness_N_m=K,
                damping_Ns_m=K*0,x_m=x.ravel(),velocity_m_s=v.ravel(),duration_s=h,
                force_N=(thermal+C*(f+g)/2).ravel(),gap_slopes=slopes,
                free_gap_m=[node["free_gap_m"] for node in nodes],
                compliance_m_N=solid["compliance_m_N"],loss_s_m=0.,tolerance_m=shared["tolerance_m"],
                **(_flow.contact(P,states) if _flow else {}))
            y = np.asarray(motion["x_m"]).reshape(n,3)
            dx = y-x
            q = -temp*np.sum(b*dx,axis=1)[:,None]/(nx*ny)
            export = kinetic_flow = mixing = friction = 0.
            if _flow:
                cells,export = imp._heat(grid,stops,states,motion,motion)
                friction = motion["friction_J"]
                q += cells.reshape(q.shape)
                _flow.velocity = np.array(motion["velocity_m_s"]).reshape(n,3)
            heat = np.asarray(step["mapping"]["covered_heat_W"])
            net = hybrid_track.network(grid=grid,k_W_mK=data["k_W_mK"],stops=stops,
                                         local_stops=report["local_stops"],faces=item["faces"])
            result = evolve(dict(kind="thermal",integrator="exponential",initial_K=T,
                times_s=[0,h],power_W=(heat+q.ravel()/h).tolist(),capacity_J_K=data["capacity_J_K"],
                links=net["links"],convection=net["convection"]))
            moved = advect(grid=grid,materials=data["materials"],temperature_K=result["temperature_K"],
                           stroke_m=dx,inlet_K=inlet_K,_momentum=_flow)
            if _flow:
                kinetic_flow,mixing = _flow.equilibrate(moved)
            predicted = motion["start_J"]+motion["contact_change_J"]
            reload = chain._reload(refined,offsets(y),(P@y[:,2]).tolist(),T,moved,predicted,contact_tolerance_J)
        except Unresolved as exc:
            return dict(out,status="unresolved_step",reason=str(exc))
        if max(abs(a-z) for z in (result["temperature_K"],moved["temperature_K"],reload["temperature_K"])
               for a,z in zip(T,z))>case["max_step_K"]:
            return dict(out,status="unresolved_step",reason="temperature change")
        # Direct endpoint energies, with fixture springs measured from the moving base.
        w = np.asarray(motion["velocity_m_s"]).reshape(n,3)
        kinetic = np.sum(np.asarray(mass_kg)[:,None]*(w*w-v*v))/2
        if _flow:
            w = _flow.velocity
            kinetic = (np.sum(_flow.end_mass[:,None]*w**2)-np.sum(mass_kg[:,None]*v**2))/2
        spring = np.sum(k*(np.diff(y,axis=0)**2-np.diff(x,axis=0)**2))/2
        mount = np.sum(C*((y-g)**2-(x-f)**2))/2
        work = np.sum(C*(g-f)*(g+f-y-x))/2
        contact = reload["contact_potential_J"]-motion["start_J"]
        mechanical = kinetic+spring+mount+contact
        reference = neutral_K*np.sum(b*dx)
        storage = np.dot(moved["capacity_J_K"],reload["temperature_K"])-np.dot(data["capacity_J_K"],T)
        flux = result["intervals"][0]
        bath = flux["environment_J"]+flux["sink_J"]
        supplied = work+reload["geometry_work_J"]+kinetic_flow-export
        residual = supplied+h*heat.sum()+moved["flow_J"]-mechanical-storage-bath-reference
        step.update(duration_s=h,motion=motion,thermal=result,transport=moved,reload=reload,
            ledger=dict(fixture_J=work,external_J=supplied,mechanical_J=mechanical,
                mechanical_balance_J=supplied+np.sum(thermal*dx)-mechanical+reload["thermal_contact_change_J"]-mixing-friction+export,
                thermal_balance_J=h*heat.sum()+q.sum()+mixing+reload["exchange_J"]+moved["flow_J"]-storage-bath,
                thermal_J=storage,bath_J=bath,reference_J=reference,optical_J=h*heat.sum(),
                reciprocal_J=q.sum(),balance_J=residual))
        if _flow:
            step["ledger"].update(kinetic_flow_J=kinetic_flow,mixing_J=mixing,
                friction_J=friction,unmapped_friction_J=export,reciprocal_J=q.sum()-friction+export,
                combined_balance_J=residual+step["flight"]["balance_J"])
        x,v,f,t,data = y,w,g,t+h,dict(moved,temperature_K=reload["temperature_K"])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
