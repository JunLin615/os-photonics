"""Single-species, fixed or RC-loaded electrode closure on a tetrahedral network."""
from itertools import combinations
from . import tetra_mesh, tetra_transport


def step(*,mesh,dt_s,previous_C,generated_A,sign,fixed_C,epsilon_r,mobility_m2_Vs,
         diffusivity_m2_s,recombination_s,electrodes,tolerance_V,max_iterations=50,
         relaxation=.5,branches=()):
    """Iterate backward Euler carrier flux with cell-centred Gauss law."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu
    from scipy.constants import epsilon_0
    num = tetra_mesh._number
    mesh = tetra_mesh.validate(mesh)
    dt = num(dt_s)
    if (num(sign) not in (-1,1) or not 0<num(relaxation)<=1 or num(tolerance_V)<=0
            or type(max_iterations)!=int or max_iterations<1 or dt<=0):
        raise ValueError("invalid sign, step or iteration controls")
    if not electrodes or electrodes.keys()-mesh["boundaries"].keys():
        raise ValueError("name one or more exterior electrodes")
    points = np.array(mesh["vertices_nm"])*1e-9
    cells = mesh["tetrahedra"]
    n = len(cells)
    xyz = points[cells]
    volume = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6
    perm = tetra_transport._vector(epsilon_r,n)*epsilon_0
    old = tetra_transport._vector(previous_C,n)
    source = tetra_transport._vector(generated_A,n)
    fixed = np.array([num(v) for v in fixed_C])
    if fixed.shape!=(n,) or min(perm)<=0:
        raise ValueError("one signed background and positive permittivity per cell")
    owners,links,contacts = {},[],{}
    rows,cols,data = [],[],[]
    rhs = np.zeros(n)
    injection = np.zeros(n)
    speeds = {}

    def factor(face):
        a,b,c = points[list(face)]
        return np.linalg.norm(np.cross(b-a,c-a))**2/3

    # Series capacitances through opposing centroid-to-face heights.
    for i,cell in enumerate(cells):
        for face in combinations(sorted(cell),3):
            if face not in owners:
                owners[face] = i
                continue
            j = owners.pop(face)
            cap = factor(face)/(volume[i]/perm[i]+volume[j]/perm[j])
            links.append((i,j,cap))
            rows.extend((i,j,i,j))
            cols.extend((i,j,j,i))
            data.extend((cap,cap,-cap,-cap))
    for name,e in electrodes.items():
        v = num(e["voltage_V"])
        speed = speeds[name] = num(e["speed_m_s"])
        density = num(e["reservoir_C_m3"])
        if min(speed,density)<0:
            raise ValueError("nonnegative reservoir and exchange speed required")
        contacts[name] = []
        for tri in mesh["boundaries"][name]:
            face = tuple(sorted(tri))
            i = owners[face]
            cap = factor(face)*perm[i]/volume[i]
            current = speed*density*(.75*factor(face))**.5
            contacts[name].append((i,cap,current))
            injection[i] += current
            rows.append(i)
            cols.append(i)
            data.append(cap)
            rhs[i] += cap*v
    matrix = coo_matrix((data,(rows,cols)),shape=(n,n)).tocsc()
    # Every disconnected component needs its own potential reference.
    from scipy.sparse.csgraph import connected_components
    count,groups = connected_components(matrix,directed=False)
    if len({groups[i] for faces in contacts.values() for i,_,_ in faces})!=count:
        raise ValueError("floating component")
    poisson = splu(matrix)
    def potential(q):
        return poisson.solve(rhs+fixed+sign*q)

    # Start from the supplied electrode potentials. For a loaded electrode
    # add a KCL row in charge units. Solve *increments*, avoiding subtraction
    # of a large static bias in the displacement current.
    initial = potential(old)
    voltages = {k:e["voltage_V"] for k,e in electrodes.items()}
    loads = {}
    anchored = set()
    for k,e in electrodes.items():
        if "load" not in e:
            anchored.update(i for i,_,_ in contacts[k])
            continue
        circuit = e["load"]
        c,g,vs = (num(circuit[name]) for name in ("capacitance_F","conductance_S","source_V"))
        if min(c,g)<0:
            raise ValueError("passive external RC required")
        j = n+len(loads)
        loads[k] = j,c,g,vs
        if c or g:
            anchored.add(j)
        rows.append(j)
        cols.append(j)
        data.append(c+dt*g)
        for i,cap,_ in contacts[k]:
            rows.extend((i,j,j))
            cols.extend((j,i,j))
            data.extend((-cap,-cap,cap))
    bridges = []
    for branch in branches:
        a,b = branch["between"]
        c,g = map(num,(branch["capacitance_F"],branch["conductance_S"]))
        if a==b or a not in loads or b not in loads or min(c,g)<0 or not (c or g):
            raise ValueError("connect two distinct loaded nodes with a passive RC")
        i,j = loads[a][0],loads[b][0]
        rows.extend((i,j,i,j))
        cols.extend((i,j,j,i))
        k = c+dt*g
        data.extend((k,k,-k,-k))
        bridges.append((a,b,c,g))
    if loads:
        size = n+len(loads)
        system = coo_matrix((data,(rows,cols)),shape=(size,size)).tocsc()
        count,groups = connected_components(system,directed=False)
        if len({groups[i] for i in anchored})!=count:
            raise ValueError("floating circuit requires a voltage or ground reference")
        coupled = splu(system)
    trial = np.r_[initial,[voltages[k] for k in loads]]
    for iteration in range(1,max_iterations+1):
        r = tetra_transport.step(mesh=mesh,dt_s=dt,previous_C=old,generated_A=source+injection,
            diffusivity_m2_s=diffusivity_m2_s,contacts_m_s=speeds,recombination_s=recombination_s,
            drift=dict(potential_V=trial[:n],mobility_m2_Vs=mobility_m2_Vs,sign=sign))
        q = np.array(r["carrier_C"])
        if loads:
            drive = np.zeros(size)
            drive[:n] = sign*(q-old)
            for k,(j,c,g,vs) in loads.items():
                net = r["contacts_A"][k]-sum(a for _,_,a in contacts[k])
                drive[j] = dt*(sign*net+g*(vs-voltages[k]))
            for a,b,c,g in bridges:
                charge = dt*g*(voltages[a]-voltages[b])
                drive[loads[a][0]] -= charge
                drive[loads[b][0]] += charge
            increments = coupled.solve(drive)
            delta = increments[:n]
            end = initial+delta
            dv = {k:float(increments[loads[k][0]]) if k in loads else 0. for k in contacts}
        else:
            end = potential(q)
            delta = end-initial
            dv = dict.fromkeys(contacts,0.)
        final = {k:v+dv[k] for k,v in voltages.items()}
        target = np.r_[end,[final[k] for k in loads]]
        error = float(np.max(abs(target-trial)))
        if error<=tolerance_V:
            break
        trial = trial+relaxation*(target-trial)
    else:
        return dict(status="unresolved",iterations=max_iterations,residual_V=error)

    def energy(phi,values):
        inside = sum(cap*(phi[i]-phi[j])**2 for i,j,cap in links)
        outside = sum(cap*(phi[i]-values[k])**2
                      for k,faces in contacts.items() for i,cap,_ in faces)
        return float(.5*(inside+outside))

    mid = (initial+end)/2
    work = sign*dt*(mid@(np.array(r["drift_out_A"])+r["diffusion_out_A"]))
    creation = sign*dt*(mid@(source-r["recombined_A"]))
    terminals = {}
    bias = source_work = dissipation = stored = correction = 0.
    gauss = matrix@end-rhs-fixed-sign*q
    vm = {k:v+.5*dv[k] for k,v in voltages.items()}
    for name,faces in contacts.items():
        v = vm[name]
        extracted = np.array(r["contact_cells_A"][name])
        displacement = sum(cap*(dv[name]-delta[i]) for i,cap,_ in faces)
        supplied = sum(current for _,_,current in faces)
        for i,cap,current in faces:
            gauss[i] -= cap*dv[name]
            extracted[i] -= current
        net = extracted.sum()
        work += sign*dt*((mid-v)@extracted)
        external = displacement-sign*dt*net
        bias += v*external
        terminals[name] = dict(injected_A=float(supplied),extracted_A=r["contacts_A"][name],
            net_out_A=float(net),supply_C=float(external),displacement_C=float(displacement))
        terminal = terminals[name]
        terminal.update(voltage_V=final[name],displacement_A=float(displacement/dt),
                        supply_A=float(external/dt))
        if name in loads:
            _,c,g,vs = loads[name]
            drop = vs-final[name]
            delivered = dt*g*drop
            capacitor = c*dv[name]
            source_work += vs*delivered
            dissipation += drop*delivered
            stored += v*capacitor
            correction += .5*dv[name]*delivered
            terminal.update(source_C=delivered,capacitor_C=capacitor,
                            kcl_error_C=float(delivered-capacitor-external),
                            resistor_J=drop*delivered,capacitor_change_J=v*capacitor)
        else:
            source_work += v*external
    branch_results = []
    for a,b,c,g in bridges:
        drop = final[a]-final[b]
        change_V = dv[a]-dv[b]
        resistive = dt*g*drop
        charge = c*change_V+resistive
        heat = drop*resistive
        storage = (vm[a]-vm[b])*c*change_V
        correction -= .5*change_V*resistive
        stored += storage
        dissipation += heat
        terminals[a]["kcl_error_C"] -= charge
        terminals[b]["kcl_error_C"] += charge
        branch_results.append(dict(between=[a,b],voltage_V=drop,out_C=charge,
                                   resistor_J=heat,capacitor_change_J=storage))
    before,after = energy(initial,voltages),energy(end,final)
    change = sum(cap*(mid[i]-mid[j])*(delta[i]-delta[j]) for i,j,cap in links)
    change += sum(cap*(mid[i]-vm[k])*(delta[i]-dv[k])
                  for k,faces in contacts.items() for i,cap,_ in faces)
    return dict(status="solved",iterations=iteration,residual_V=error,transport=r,
        potential_V=end.tolist(),initial_V=initial.tolist(),terminals=terminals,
        field_initial_J=before,field_final_J=after,field_work_J=float(work),
        creation_J=float(creation),supply_J=float(bias),
        field_change_J=float(change),balance_J=float(bias+creation-work-change),
        gauss_error_C=float(max(abs(gauss))),electrode_V=final,
        branches=branch_results,source_J=float(source_work),resistor_J=dissipation,capacitor_change_J=stored,
        endpoint_correction_J=correction,
        combined_balance_J=float(source_work+creation-work-change-stored-dissipation-correction))


def expose(*,device,previous_C,frames,thermal=None):
    """Drive an electrode network with per-cell, incoherent absorbed spectra."""
    from .tetra_network import _photocarriers
    if not frames:
        raise ValueError("expected nonempty exposure sequence")
    n = len(device["mesh"]["tetrahedra"])
    device = dict(device,electrodes={k:e.copy() for k,e in device["electrodes"].items()})
    history = []
    if thermal is not None:
        from . import tetra_heat
        from .tetra_network import _cell
        import numpy as np
        import math
        carrier = tetra_mesh._number(thermal["carrier_J_C"])
        nodes = thermal["previous_K"]
        shunts = thermal["shunt_cells"]
        paths = thermal["branch_cells"]
        if (carrier<0 or set(shunts)!={k for k,e in device["electrodes"].items() if "load" in e}
                or len(paths)!=len(device.get("branches",()))):
            raise ValueError("require nonnegative carrier energy and one cell per RC")
        for i in [*shunts.values(),*paths]:
            _cell(i,n)
    else:
        carrier = 0.
    for frame in frames:
        if not frame["lines"]:
            raise ValueError("supply explicit zero watts for dark frames")
        for k,v in frame.get("source_V",{}).items():
            contact = device["electrodes"][k]
            contact["load"] = dict(contact["load"],source_V=tetra_mesh._number(v))
        prompt,amps,watts = _photocarriers(frame["lines"],carrier,n)
        result = step(**device,dt_s=frame["dt_s"],previous_C=previous_C,generated_A=amps)
        if result["status"]!="solved":
            return dict(status="unresolved",history=history,failed=result)
        if thermal is not None:
            r = result["transport"]
            dt = frame["dt_s"]
            resistors = np.zeros(n)
            for k,i in shunts.items():
                resistors[i] += result["terminals"][k]["resistor_J"]
            for i,b in zip(paths,result["branches"]):
                resistors[i] += b["resistor_J"]
            recombined = carrier*np.array(r["recombined_A"])
            heat = prompt+recombined+resistors/dt
            t = tetra_heat.solve(mesh=device["mesh"],dt_s=dt,previous_K=nodes,
                                 absorbed_W=heat,**thermal["network"])
            nodes = t["node_K"]
            net = math.fsum(v["net_out_A"] for v in result["terminals"].values())
            bath = dt*(t["fixed_out_W"]+math.fsum(t["convection_out_W"].values()))
            dq = math.fsum(np.array(r["carrier_C"])-previous_C)
            # Single-species electrostatic creation and signed field work
            # retain separate reservoirs. Neither is implicit lattice heat.
            balance = math.fsum([watts*dt,result["source_J"],result["creation_J"],
                -result["field_work_J"],-result["field_change_J"],-result["capacitor_change_J"],
                -result["endpoint_correction_J"],-carrier*dq,-carrier*net*dt,-bath,-t["storage_J"]])
            result.update(thermal=t,heat_W=heat.tolist(),resistor_cell_J=resistors.tolist(),
                prompt_W=prompt.tolist(),recombination_W=recombined.tolist(),bath_J=bath,
                carrier_change_J=carrier*dq,carrier_export_J=carrier*net*dt,
                total_balance_J=balance,charge_balance_C=dq+dt*(net+math.fsum(r["recombined_A"])-math.fsum(amps)))
        previous_C = result["transport"]["carrier_C"]
        for k,v in result["electrode_V"].items():
            device["electrodes"][k]["voltage_V"] = v
        history.append(dict(result,absorbed_W=watts,generated_A=amps.tolist()))
    return dict(status="completed",history=history,carrier_C=previous_C,electrode_V=result["electrode_V"],
                source_V={k:e["load"]["source_V"] for k,e in device["electrodes"].items() if "load" in e})


def example():
    mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000],[0,0,-1000]],
                tetrahedra=[[0,1,2,3],[0,1,2,4]],regions=["top","bottom"],
                boundaries=dict(a=[[0,1,3]],b=[[0,2,4]],
                                wall=[[0,2,3],[1,2,3],[0,1,4],[1,2,4]]))
    contact = dict(speed_m_s=100,reservoir_C_m3=.01)
    device = dict(mesh=mesh,sign=-1,fixed_C=[0,0],epsilon_r=[10,10],
                  mobility_m2_Vs=[.001]*2,diffusivity_m2_s=[1e-5]*2,recombination_s=4e-9,
                  electrodes=dict(a=dict(contact,voltage_V=0),b=dict(contact,voltage_V=.1)),
                  tolerance_V=1e-10)
    return dict(device=device,previous_C=[0,0],
                frames=[dict(dt_s=dt,lines=[dict(wavelength_nm=600,absorbed_W=[p,0],
                                                 quantum_yield=[.5,.5])])
                        for dt,p in [(1e-9,1e-8),(2e-9,0)]])


def loaded_example():
    case = example()
    case["device"]["electrodes"]["b"]["load"] = dict(
        source_V=.2,conductance_S=1e-7,capacitance_F=2e-16)
    return case


def bridge_example():
    case = loaded_example()
    d = case["device"]
    d["electrodes"]["a"]["load"] = dict(source_V=-.2,conductance_S=1e-7,capacitance_F=2e-16)
    d["branches"] = [dict(between=["a","b"],conductance_S=1.5e-7,capacitance_F=1e-16)]
    case["frames"][1]["source_V"] = dict(a=0,b=0)
    case["thermal"] = dict(previous_K=[300]*5,carrier_J_C=1,shunt_cells=dict(a=0,b=1),
        branch_cells=[0],network=dict(conductivity_W_mK=[1,1],capacity_J_K=[1e-14,2e-14],
        boundaries=dict(a={},b={},wall=dict(ambient_K=300,h_W_m2K=1e5))))
    return case
