"""Real-time Maxwell fields and Ohmic energy in a finite cavity or causally padded vacuum."""
from itertools import product
import json
import math
import sys

C = 299792458.
MU = 4e-7*math.pi
EPS = 1/(MU*C*C)


def sheet_drives(*, shape, pitch_nm, courant, steps, axis, indices, lines, window=None):
    """Sample two finite electric sheets for counterpropagating vacuum reference waves."""
    import numpy as np

    def real(x):
        return type(x) in (float,int) and math.isfinite(x)

    if (len(shape)!=3 or any(type(n)!=int or n<2 for n in shape)
            or axis not in ("x","y","z") or type(steps)!=int or steps<1
            or not real(courant) or not 0<courant<1/math.sqrt(3)
            or not real(pitch_nm) or pitch_nm<=0 or not lines):
        raise ValueError("supply Yee geometry, normal and spectral lines")
    i = "xyz".index(axis)
    u,v = (i+1)%3,(i+2)%3
    if (len(indices)!=2 or not all(type(j) is int for j in indices)
            or not 0<indices[0]<indices[1]<shape[i]):
        raise ValueError("give increasing interior sheet node indices")
    if window is None:
        window = [1.]*steps
    if len(window)!=steps or not all(map(real,window)):
        raise ValueError("give a finite real multiplier per half step")
    dx = pitch_nm*1e-9
    time = (np.arange(steps)+.5)*courant*dx/C
    separation = (indices[1]-indices[0])*dx
    waves = []
    for line in lines:
        if set(line)!={"wavelength_nm","angle_deg","azimuth_deg","forward_V_m","backward_V_m"}:
            raise ValueError("specify wavelength, angles and both tangential amplitudes")
        wavelength,angle,azimuth = (line[k] for k in ("wavelength_nm","angle_deg","azimuth_deg"))
        if (not all(map(real,(wavelength,angle,azimuth))) or not 0<=angle<90
                or wavelength<=2*courant*pitch_nm):
            raise ValueError("require positive sub-Nyquist lines and polar angle in [0,90)")
        pairs = np.asarray([line["forward_V_m"],line["backward_V_m"]])
        if pairs.shape!=(2,2,2) or pairs.dtype.kind not in "fiu" or not np.isfinite(pairs).all():
            raise ValueError("give complex pairs for s and t in both directions")
        theta,phi = map(math.radians,(angle,azimuth))
        k = math.tau/(wavelength*1e-9)
        t = np.array([math.cos(phi),math.sin(phi)])
        basis = np.array([[-t[1],t[0]],t])
        cosine = math.cos(theta)
        admittance = np.array([cosine,1/cosine])/(MU*C)
        phase = k*cosine*separation
        if abs(math.sin(phase))<1e-12:
            raise ValueError("change sheet spacing to separate the outgoing waves")
        p = np.exp(1j*phase)
        # Reference forward at the upper sheet and backward at the lower sheet.
        emitted = np.linalg.solve([[p,1],[1,p]],pairs[...,0]+1j*pairs[...,1])
        currents = (-2*admittance*emitted)@basis/dx
        waves.append((currents,k*math.sin(theta)*t,np.exp(-1j*C*k*time)))

    drives = []
    for side,node in enumerate(indices):
        for component,j in enumerate((u,v)):
            other = v if j==u else u
            for a,b in product(range(shape[j]),range(1,shape[other])):
                ijk = [0]*3
                ijk[i],ijk[j],ijk[other] = node,a,b
                xy = dx*np.array([ijk[q]+.5*(q==j) for q in (u,v)])
                trace = sum(J[side,component]*np.exp(1j*(kt@xy))*clock for J,kt,clock in waves)
                values = window*trace.real
                if not np.isfinite(values).all():
                    raise ValueError("nonfinite sheet drive")
                drives.append(dict(axis="xyz"[j],ijk=ijk,J_A_m2=values.tolist()))
    return drives


def solve(*, source, shape, pitch_nm, courant, steps, cells, drives, probes, save_fields=False, vacuum_padding=None,
          absorber=None, wavelengths_nm=None, nodes=24, heat=None, block_x=None, disk=False, plane_readout=None):
    """Integrate edge E and face H with prescribed half-step free currents."""
    return _solve(source=source, shape=shape, pitch_nm=pitch_nm, courant=courant, steps=steps,
                  cells=cells, drives=drives, probes=probes, save_fields=save_fields,
                  vacuum_padding=vacuum_padding, absorber=absorber, wavelengths_nm=wavelengths_nm,
                  nodes=nodes, heat=heat, block_x=block_x, disk=disk, plane_readout=plane_readout)


def _overlaps(request, xyz, substrate):
    """Sparse optical-voxel fractions per thermal cell, one row per material."""
    import numpy as np
    from scipy.sparse import csr_matrix

    if (set(substrate)!={"shape","origin_m","spacing_m","frame"} or substrate["frame"]!="bench"
            or len(substrate["shape"])!=3
            or any(type(n)!=int or n<1 for n in substrate["shape"])):
        raise ValueError("require a bench-frame Cartesian substrate")
    shape = substrate["shape"]
    h = np.asarray(substrate["spacing_m"],float)
    origin = np.asarray(substrate["origin_m"],float)
    if (h.shape!=(3,) or origin.shape!=(3,) or not np.isfinite(origin).all()
            or not np.isfinite(h).all() or not (h>0).all()):
        raise ValueError("require a finite substrate origin and positive spacing")
    dx = request["pitch_nm"]*1e-9
    # Work in optical cell units relative to the optical origin.
    base = (origin-request["heat"]["origin_m"])/dx
    cuts = [a+np.arange(n+1)*(b/dx) for a,b,n in zip(base,h,shape)]
    ids,values,ptr = [],[],[0]
    for voxel in xyz:
        axes = []
        for x,edges in zip(voxel,cuts):
            lo = max(0,edges.searchsorted(x,side="right")-1)
            hi = min(len(edges)-1,edges.searchsorted(x+1))
            axes.append([(i,min(x+1,edges[i+1])-max(x,edges[i])) for i in range(lo,hi)])
        for terms in product(*axes):
            index,fractions = zip(*terms)
            ids.append(np.ravel_multi_index(index,shape,order="F"))
            values.append(math.prod(fractions))
        ptr.append(len(ids))
    weights = csr_matrix((values,ids,ptr),shape=(len(xyz),math.prod(shape)))
    if not np.allclose(weights.sum(axis=1),1.,rtol=0,atol=1e-12):
        raise ValueError("substrate must cover every optical material voxel")
    return weights,dx**3/math.prod(h)


def _material_table(law,cell,reference,low,high,real):
    """Validate absolute material knots once, keeping pole identity by position."""
    from bisect import bisect_right

    source = law.get("source")
    rows = law["table"]
    if (set(law)!={"table","source"} or not isinstance(source,str) or not source.strip()
            or not isinstance(rows,list) or len(rows)<2):
        raise ValueError("provide a sourced material table with at least two knots")
    keys = {"epsilon_r","sigma_S_m"}
    if "lorentz" in cell:
        keys.add("lorentz")
    temperatures = []
    for row in rows:
        if (set(row)!=keys|{"temperature_K"} or not real(row["temperature_K"])
                or row["temperature_K"]<=0 or not real(row["epsilon_r"]) or row["epsilon_r"]<1
                or not real(row["sigma_S_m"]) or row["sigma_S_m"]<0
                or len(row.get("lorentz",[]))!=len(cell.get("lorentz",[]))):
            raise ValueError("give absolute passive properties and preserve pole count at each knot")
        for pole in row.get("lorentz",[]):
            if (set(pole)!={"omega_rad_s","gamma_s_inv","delta_epsilon"}
                    or not all(map(real,pole.values())) or pole["omega_rad_s"]<=0
                    or pole["delta_epsilon"]<=0 or pole["gamma_s_inv"]<0):
                raise ValueError("invalid Lorentz table knot")
        temperatures.append(row["temperature_K"])
    if (temperatures[0]>low or temperatures[-1]<high
            or any(a>=b for a,b in zip(temperatures,temperatures[1:]))
            or reference not in temperatures
            or any(rows[temperatures.index(reference)][k]!=cell[k] for k in keys)):
        raise ValueError("ordered knots must cover valid_K and match the reference cell at reference_K")

    def evaluate(t):
        if not temperatures[0]<=t<=temperatures[-1]:
            raise ValueError("temperature outside material table")
        i = min(bisect_right(temperatures,t),len(rows)-1)
        a,b = rows[i-1],rows[i]
        weight = (t-temperatures[i-1])/(temperatures[i]-temperatures[i-1])

        def blend(left,right,key):
            return (1-weight)*left[key]+weight*right[key]

        hot = dict(cell,epsilon_r=blend(a,b,"epsilon_r"),sigma_S_m=blend(a,b,"sigma_S_m"))
        if "lorentz" in cell:
            hot["lorentz"] = [{k:blend(p,q,k) for k in p} for p,q in zip(a["lorentz"],b["lorentz"])]
        return hot
    return evaluate


def _windows(wavelengths_nm,gates,steps,dt):
    if (not isinstance(wavelengths_nm,list) or not wavelengths_nm or
            not all(type(x) in (int,float) and 2*C*dt*1e9<x<math.inf for x in wavelengths_nm)
            or len(set(wavelengths_nm))!=len(wavelengths_nm)):
        raise ValueError("give distinct sub-Nyquist vacuum wavelengths")
    if gates is None:
        gates = [[0,steps]]
    if (not isinstance(gates,list) or not gates or
            any(not isinstance(g,list) or len(g)!=2 or not all(type(i) is int for i in g)
                or not 0<=g[0]<g[1]<=steps for g in gates)):
        raise ValueError("give nonempty half-open sample index ranges")
    return gates


def probe_spectrum(*, optical, wavelengths_nm, gates=None):
    """Finite-record probe integrals, also valid after time-dependent material changes."""
    import numpy as np
    steps,dt = optical["steps"],optical["dt_s"]
    traces = np.asarray([p["E_V_m"] for p in optical["probes"]])
    if (optical["status"]!="computed" or not len(traces) or traces.shape!=(len(traces),steps)
            or traces.dtype.kind not in "fiu" or not np.isfinite(traces).all()
            or type(dt) not in (int,float) or not 0<dt<math.inf):
        raise ValueError("require completed optical probe traces")
    gates = _windows(wavelengths_nm,gates,steps,dt)
    records = []
    for start,stop in gates:
        samples = np.arange(start+1,stop+1,dtype=float)
        lines = []
        for wavelength in wavelengths_nm:
            phase = math.tau*C*dt/(wavelength*1e-9)
            z = traces[:,start:stop] @ (dt*np.exp(1j*phase*samples))
            lines.append(dict(wavelength_nm=wavelength,trace_V_s_m=np.column_stack((z.real,z.imag)).tolist()))
        records.append(dict(indices=[start,stop],lines=lines))
    return dict(phase="exp(-iwt)",time_origin="pulse_start",dt_s=dt,
                probes=[dict(ijk=p["ijk"],axis=p["axis"]) for p in optical["probes"]],gates=records)


def train(*, request, reference_K, valid_K, slopes, thermal, initial_K,
          pulses, integrator="backward_euler", substrate=None,
          feedback=False, sample_s=(), source_steps=(), peak_limit=None, spatial_error=None, probe_readout=None,
          resume=None, stop_at=None, output=None, plane_stream=None):
    """Rebuild the optical material at each isolated pulse's initial temperature."""
    try:
        import numpy as np
        from os_physics import solve as physics
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    segmented = resume is not None or stop_at is not None or output is not None
    saved = None
    if plane_stream is not None:
        if (not hasattr(plane_stream,"write") or plane_stream is output or plane_stream is resume
                or not request.get("plane_readout")):
            raise ValueError("use plane_readout and a separate fresh binary plane stream")
    if segmented or plane_stream is not None:
        if not feedback or (resume is not None and resume is output):
            raise ValueError("use feedback and separate input and output streams")
        schedule = dict(request=request,reference_K=reference_K,valid_K=valid_K,slopes=slopes,
                        thermal=thermal,initial_K=initial_K,pulses=pulses,integrator=integrator,
                        substrate=substrate,feedback=feedback,sample_s=sample_s,source_steps=source_steps,
                        peak_limit=peak_limit,spatial_error=spatial_error,probe_readout=probe_readout)
        if stop_at is not None:
            pulse_stop,step_stop = stop_at
            if (type(pulse_stop)!=int or not 0<=pulse_stop<len(pulses)
                    or type(step_stop)!=int or not 0<step_stop<request["steps"]):
                raise ValueError("stop_at requires a pulse index and an interior step count")
        else:
            pulse_stop = step_stop = None
        digest,_,_,_ = _checkpoint(dict(schedule=schedule,steps=request["steps"]),
                                   resume,step_stop,output)
        if resume is not None:
            with np.load(resume,allow_pickle=False) as archive:
                if archive["schema"].item()!="yee3d-train-1" or archive["digest"].item()!=digest:
                    raise ValueError("train checkpoint version or schedule mismatch")
                saved = json.loads(archive["train"].item())
                saved_step = archive["step"].item()
                if stop_at is not None and pulse_stop<saved["pulse"]:
                    raise ValueError("cannot stop before saved pulse")
            resume.seek(0)
        if plane_stream is not None:
            steps = request["steps"]
            start = saved["pulse"]*steps+saved_step if saved else 0
            stop = pulse_stop*steps+step_stop if stop_at is not None else len(pulses)*steps
            if stop<=start:
                raise ValueError("advance beyond the checkpoint step")
            header = dict(schema="yee-train-planes-1",schedule=schedule,start=start,stop=stop)
            np.save(plane_stream,np.array(json.dumps(header,allow_nan=False)),allow_pickle=False)
    cells = request["cells"]
    heat = request.get("heat")
    if not cells or not heat or "clock" in heat:
        raise ValueError("use material cells and single-pulse heat bins without clock")
    xyz = np.asarray([cell["ijk"] for cell in cells])
    shape = xyz.max(axis=0)-xyz.min(axis=0)+1
    sites = np.ravel_multi_index((xyz-xyz.min(axis=0)).T,shape,order="F")
    if substrate is not None:
        weights,ratio = _overlaps(request,xyz,substrate)
        shape = substrate["shape"]
    if (not {"k_W_mK","capacity_J_m3K"}<=set(thermal)
            or set(thermal)-{"k_W_mK","capacity_J_m3K","faces","contacts"}):
        raise ValueError("supply thermal properties on the chosen grid")
    low,high = valid_K
    state = np.asarray(initial_K,float)
    def real(x):
        return type(x) in (int,float) and math.isfinite(x)
    if (not all(map(real,(low,high,reference_K))) or not 0<low<=reference_K<=high
            or state.shape!=(math.prod(shape),) or not np.all((state>=low)&(state<=high))
            or len(slopes)!=len(cells) or not pulses):
        raise ValueError("require valid kelvin range, initial grid, slopes and pulse schedule")
    if peak_limit is not None:
        if (set(peak_limit)!={"source","sample_error_K","max_K"}
                or not isinstance(peak_limit["source"],str) or not peak_limit["source"].strip()
                or not real(peak_limit["max_K"]) or peak_limit["max_K"]<=0
                or not real(peak_limit["sample_error_K"]) or peak_limit["sample_error_K"]<0
                or isinstance(thermal["k_W_mK"],dict)):
            raise ValueError("supply sourced sample error and peak limit on a fixed conductive network")
        bath = 0.
        for face in thermal.get("faces",{}).values():
            if not face:
                continue
            if set(face) not in ({"temperature_K"},{"h_W_m2K","ambient_K"}) or not all(map(real,face.values())):
                raise ValueError("peak bounds require insulated faces or constant temperature or convection")
            bath = max(bath,face.get("temperature_K",face.get("ambient_K")))
        capacity = np.asarray(thermal["capacity_J_m3K"],float)
        error = peak_limit["sample_error_K"]

    spatial_K = 0.
    if spatial_error is not None:
        if (peak_limit is None or not isinstance(spatial_error,dict)
                or set(spatial_error)!={"source","voxel_W_m3","grid_W_m3"}
                or not isinstance(spatial_error["source"],str) or not spatial_error["source"].strip()):
            raise ValueError("supply peak_limit and sourced voxel and thermal grid error bounds")
        for key,size in (("voxel_W_m3",len(cells)),("grid_W_m3",state.size)):
            rows = spatial_error[key]
            if (not isinstance(rows,list) or len(rows)!=len(pulses)
                    or any(not isinstance(r,list) or len(r)!=size or
                           not all(real(x) and x>=0 for x in r) for r in rows)):
                raise ValueError("supply nonnegative spatial source errors per pulse and cell")
        if (capacity.shape not in ((),state.shape) or not np.isfinite(capacity).all()
                or not (capacity>0).all()):
            raise ValueError("require positive volumetric capacity per grid cell")

    def enclose(history,times,sources=None):
        # At a hottest node above all baths, conductive inflow is nonpositive.
        if peak_limit is None:
            return
        for i,(a,b) in enumerate(zip(times,times[1:])):
            rate = 0. if sources is None else max(0.,float(np.max(np.asarray(sources[i])/capacity)))
            start = max(bath,float(history[i].max())+error)
            upper = start+(b-a)*rate
            if not math.isfinite(upper):
                raise ValueError("nonfinite peak enclosure")
            run["peak_upper_K"] = max(run["peak_upper_K"],upper)

    tables = {}
    for i,(row,cell) in enumerate(zip(slopes,cells)):
        if "table" in row:
            tables[i] = _material_table(row,cell,reference_K,low,high,real)
            continue
        if "lorentz" in row:
            if (len(row["lorentz"])!=len(cell.get("lorentz",[]))
                    or any(set(law)!={"omega_rad_s","gamma_s_inv","delta_epsilon"}
                           or not all(map(real,law.values())) for law in row["lorentz"])):
                raise ValueError("give three absolute slopes per kelvin per Lorentz pole")
        if (set(row)-{"lorentz"}!={"epsilon_r_K_inv","sigma_S_m_K"}
                or not all(real(row[key]) for key in ("epsilon_r_K_inv","sigma_S_m_K"))):
            raise ValueError("require linear permittivity and conductivity slopes for each cell")
    for pulse in pulses:
        if set(pulse)!={"current_scale","cooling_s"} or not real(pulse["current_scale"]):
            raise ValueError("give current_scale and a relative cooling_s clock per pulse")
        times = pulse["cooling_s"]
        if (not times or not all(map(real,times)) or times[0]!=0
                or any(a>=b for a,b in zip(times,times[1:]))):
            raise ValueError("cooling_s must increase from zero after the optical record")

    if type(feedback)!=bool or (not feedback and (len(sample_s) or len(source_steps))):
        raise ValueError("extra thermal samples require within-pulse feedback")
    if feedback:
        if request.get("wavelengths_nm") is not None:
            raise ValueError("stationary Green comparison unavailable for varying media")
        duration = request["steps"]*(request["courant"]*(request["pitch_nm"]*1e-9)/C)
        if (not all(real(t) and 0<t<duration for t in sample_s)
                or any(a>=b for a,b in zip(sample_s,sample_s[1:]))):
            raise ValueError("sample_s must increase strictly inside the pulse")

    def properties(material):
        hot = []
        for i,(cell,temperature,law) in enumerate(zip(cells,material,slopes)):
            if i in tables:
                hot.append(tables[i](float(temperature)))
                continue
            rise = float(temperature)-reference_K
            hot.append(dict(cell,epsilon_r=cell["epsilon_r"]+rise*law["epsilon_r_K_inv"],
                            sigma_S_m=cell["sigma_S_m"]+rise*law["sigma_S_m_K"]))
            if "lorentz" in law:
                hot[-1]["lorentz"] = [{key:pole[key]+rise*slope[key] for key in pole}
                                      for pole,slope in zip(cell.get("lorentz",[]),law["lorentz"])]
        return hot

    runs = []
    result = dict(source=request["source"],status="computed",pulses=runs,
                  sampled_peak_K=float(state.max()),heat_J=0.)
    if tables:
        result["material_tables"] = [dict(cell_index=i,**slopes[i]) for i in tables]
    if saved is not None:
        result = saved["result"]
        runs = result["pulses"]
        state = np.asarray(saved["state"])
    for pulse_index,pulse in enumerate(pulses):
        if spatial_error is not None:
            # Positive overlap transfer preserves componentwise absolute bounds.
            voxel = np.asarray(spatial_error["voxel_W_m3"][pulse_index],float)
            if substrate is None:
                mapped_error = np.zeros_like(state)
                mapped_error[sites] = voxel
            else:
                mapped_error = (weights.T @ voxel)*ratio
            combined = mapped_error+spatial_error["grid_W_m3"][pulse_index]
            rate = float(np.max(combined/capacity))
            duration = request["steps"]*(request["courant"]*(request["pitch_nm"]*1e-9)/C)
            spatial_K += rate*duration
            if not math.isfinite(spatial_K):
                raise ValueError("nonfinite spatial error budget")
        # Recompute only the small cumulative error budget for earlier pulses.
        if saved is not None and pulse_index<saved["pulse"]:
            continue
        restoring = saved is not None and pulse_index==saved["pulse"]
        material = state[sites] if substrate is None else weights @ state
        if restoring:
            material = np.asarray(runs[-1]["material_K"])
        hot = properties(material)
        drives = [dict(d,J_A_m2=[j*pulse["current_scale"] for j in d["J_A_m2"]])
                  for d in request["drives"]]
        run = dict(pulse,initial_K=state.tolist(),material_K=material.tolist())
        if spatial_error is not None:
            run["spatial_error"] = dict(mapped_W_m3=mapped_error.tolist(),combined_W_m3=combined.tolist(),
                                        max_rate_K_s=rate,cumulative_K=spatial_K)
        if tables:
            run["initial_cells"] = hot
        if peak_limit is not None:
            run["peak_upper_K"] = float(state.max())+error
        if restoring:
            run = runs[-1]
        else:
            runs.append(run)

        def refresh(native,a,b,density):
            nonlocal state
            grid = dict(native if substrate is None else substrate,**thermal)
            if substrate is not None:
                density = (weights.T @ density[sites])*ratio
            times = [a]+[t for t in sample_s if a<t<b]+[b]
            relative = [t-a for t in times]
            log = dict(source=request["source"],frame="bench",times_s=relative,law="hold",
                       generation_W_m3=[density.tolist()]*(len(times)-1))
            response = physics(dict(kind="thermal",grid=grid,initial_K=state.tolist(),
                                    times_s=relative,integrator=integrator,
                                    generation_history=dict(optical=log)))
            history = np.asarray(response["history_K"])
            enclose(history,relative,log["generation_W_m3"])
            state = history[-1]
            result["sampled_peak_K"] = max(result["sampled_peak_K"],float(history.max()))
            result["temperature_K"] = state.tolist()
            temp = state[sites] if substrate is None else weights @ state
            run["updates"].append(dict(times_s=times,thermal=response,end_material_K=temp.tolist()))
            if not np.all((history>=low)&(history<=high)):
                return None
            return properties(temp)

        case = dict(request,cells=hot,drives=drives)
        if feedback:
            if not restoring:
                run["updates"] = []
            checkpoint = None
            if segmented and (restoring or pulse_index==pulse_stop):
                checkpoint = (digest,resume if restoring else None,
                              step_stop if pulse_index==pulse_stop else None,output)

            def snapshot(changes):
                return dict(result=result,state=state.tolist(),pulse=pulse_index,changes=changes)

            optical = _solve(**case,refresh=refresh,source_steps=source_steps,
                             checkpoint=checkpoint,snapshot=snapshot,plane_stream=plane_stream)
            if optical["status"]=="paused":
                return dict(optical,pulse_index=pulse_index)
            if optical["status"]=="temperature_out_of_range":
                run["partial"] = optical
                result["heat_J"] += optical["heat_J"]
                return dict(result,status="temperature_out_of_range",failed_stage="heating")
        else:
            optical = solve(**case)
        run["optical"] = optical
        if probe_readout is not None:
            run["probe_spectrum"] = probe_spectrum(optical=optical,**probe_readout)
        transfer = optical["heat"]
        log = transfer["generation_history"]
        grid = dict(transfer["grid"] if substrate is None else substrate,**thermal)
        if substrate is not None and not feedback:
            optical_log = log["optical"]
            densities = np.asarray(optical_log["generation_W_m3"])[:,sites]
            mapped = (weights.T @ densities.T).T*ratio
            log = dict(optical=dict(optical_log,generation_W_m3=mapped.tolist()))
        result["heat_J"] += transfer["heat_J"]
        phases = [("cooling",pulse["cooling_s"])]
        if not feedback:
            phases.insert(0,("heating",log["optical"]["times_s"]))
        for name,times in phases:
            if len(times)==1:
                continue
            response = physics(dict(kind="thermal",grid=grid,initial_K=state.tolist(),
                                    times_s=times,integrator=integrator,
                                    generation_history=log if name=="heating" else None))
            run[name] = response
            history = np.asarray(response["history_K"])
            enclose(history,times,log["optical"]["generation_W_m3"] if name=="heating" else None)
            state = history[-1]
            result["sampled_peak_K"] = max(result["sampled_peak_K"],float(history.max()))
            result["temperature_K"] = state.tolist()
            if not np.all((history>=low)&(history<=high)):
                return dict(result,status="temperature_out_of_range",failed_stage=name)
    if peak_limit is not None:
        lower = result["sampled_peak_K"]-error
        upper = max(r["peak_upper_K"] for r in runs)
        if lower>upper:
            raise ValueError("sampled peak inconsistent with assumed error")
        if spatial_error is not None:
            result["spatial_error"] = dict(source=spatial_error["source"],cumulative_K=spatial_K,
                                           nominal_range_K=[lower,upper])
            lower -= spatial_K
            upper += spatial_K
        limit = peak_limit["max_K"]
        result["conditional_peak"] = dict(**peak_limit,range_K=[lower,upper],
            status="fail" if lower>limit else "pass" if upper<=limit else "unresolved")
    return result


def record(request, *, planes, output, resume=None, stop_step=None, checkpoint=None):
    """Stream cell-centred tangential E and H to a fresh binary file."""
    import numpy as np
    shape = request["shape"]
    if not planes or not hasattr(output,"write"):
        raise ValueError("supply planes and a fresh binary stream")
    _validate_planes(planes,shape)
    segmented = resume is not None or stop_step is not None or checkpoint is not None
    if output is checkpoint or output is resume or (resume is not None and resume is checkpoint):
        raise ValueError("use separate files for records and checkpoints")
    previous = {}

    def sample(step,e,h,pad,dt):
        if h is None:
            header = dict(schema="yee-planes-1",request=request,planes=planes,dt_s=dt)
            if segmented:
                header.update(schema="yee-planes-2",start=step,stop=stop_step or request["steps"])
            np.save(output,np.array(json.dumps(header,allow_nan=False)),allow_pickle=False)
        for _,fields in _samples(planes,shape,previous,e,h,pad):
            np.save(output,fields,allow_pickle=False)

    state = _checkpoint(request,resume,stop_step,checkpoint) if segmented else None
    return _solve(**request,observe=sample,checkpoint=state)


def project(stream, *, wavelengths_nm):
    """Recover complex pulse spectra and signed plane flux without replaying Yee."""
    import numpy as np
    streams = stream if isinstance(stream,(tuple,list)) else [stream]
    start = 0
    segments = []
    for part in streams:
        info = json.loads(np.load(part,allow_pickle=False).item())
        version = info.pop("schema")
        if version=="yee-planes-1":
            lo,hi = 0,info["request"]["steps"]
        elif version=="yee-planes-2":
            lo,hi = info.pop("start"),info.pop("stop")
        else:
            raise ValueError("unknown Yee plane archive")
        if start==0:
            header = info
        if (type(lo)!=int or type(hi)!=int or start!=lo or not lo<hi<=header["request"]["steps"]
                or header!=info):
            raise ValueError("mismatched or out-of-order Yee segments")
        segments.append((part,range(lo,hi)))
        start = hi
    if not segments or start!=header["request"]["steps"]:
        raise ValueError("incomplete Yee record")
    dt,request = header["dt_s"],header["request"]
    add,finish = _projection(request,header["planes"],dt,wavelengths_nm)
    for stream,steps in segments:
        for step in steps:
            for i in range(len(header["planes"])):
                add(step,i,np.load(stream,allow_pickle=False))
        if stream.read(1):
            raise ValueError("unexpected data after plane archive")

    return finish()


def _validate_planes(planes,shape):
    if not isinstance(planes,(list,tuple)) or not planes:
        raise ValueError("supply a list of planes")
    for p in planes:
        if (not isinstance(p,dict) or set(p)!={"axis","index"} or p["axis"] not in ("x","y","z")
                or type(p["index"])!=int or not 0<=p["index"]<shape["xyz".index(p["axis"])]):
            raise ValueError("require normal axis and a cell index in the physical box")


def _samples(planes,shape,previous,e,h,pad):
    import numpy as np
    for number,p in enumerate(planes):
        i = "xyz".index(p["axis"])
        u,v = (i+1)%3,(i+2)%3

        def centre(field,j,electric):
            # Four parallel edges for E or two opposite faces for H.
            values = []
            for offset in product(*[(0,1) if (k!=j)==electric else (0,) for k in range(3)]):
                key = [slice(pad+a,pad+a+n) for a,n in zip(offset,shape)]
                key[i] = pad+p["index"]+offset[i]
                tile = field[j][tuple(key)]
                values.append(tile.T if u>v else tile)
            return np.mean(values,axis=0)

        end = np.stack([centre(e,j,True) for j in (u,v)])
        if h is None:
            previous[number] = end
            continue
        mid = .5*(previous[number]+end)
        previous[number] = end
        fields = np.stack([*mid,centre(h,u,False),centre(h,v,False)])
        if not np.isfinite(fields).all():
            raise ValueError("nonfinite plane sample")
        yield number,fields


def _projection(request,specs,dt,wavelengths_nm,storage=None,prefix=""):
    import numpy as np
    lines = np.asarray(wavelengths_nm)
    if (lines.ndim!=1 or not len(lines) or lines.dtype.kind not in "fiu"
            or not np.isfinite(lines).all() or np.any(lines*1e-9<=2*C*dt)):
        raise ValueError("use finite positive sub-Nyquist vacuum wavelengths")
    phase = 2*np.pi*C*dt/(lines*1e-9)
    area = (request["pitch_nm"]*1e-9)**2
    planes,accum = [],[]
    flux = np.zeros(len(specs))
    if storage is not None:
        storage[prefix+"flux"] = flux
    for p in specs:
        i = "xyz".index(p["axis"])
        u,v = (i+1)%3,(i+2)%3
        planes.append(dict(p,basis=["xyz"[u],"xyz"[v]],flux_J=0.))
        accum.append(np.zeros((len(lines),4,request["shape"][u],request["shape"][v]),complex))

        if storage is not None:
            storage[prefix+str(len(accum))] = accum[-1].view(np.float64)

    def add(step,i,f):
        a = accum[i]
        if f.shape!=a.shape[1:] or f.dtype!=np.float64 or not np.isfinite(f).all():
            raise ValueError("invalid Yee plane sample")
        flux[i] += float(dt*area*np.sum(f[0]*f[3]-f[1]*f[2]))
        for row,weight in zip(a,dt*np.exp(1j*(step+.5)*phase)):
            row += weight*f

    def finish():
        def pairs(a):
            return np.stack((a.real,a.imag),axis=-1).tolist()

        for plane,a,energy in zip(planes,accum,flux):
            plane["flux_J"] = float(energy)
            cross = a[:,0]*a[:,3].conj()-a[:,1]*a[:,2].conj()
            plane.update(E_V_s_m=pairs(a[:,:2]),H_A_s_m=pairs(a[:,2:]),
                         flux_J_Hz=(2*area*cross.real.sum(axis=(1,2))).tolist())
        result = dict(request=request,dt_s=dt,wavelengths_nm=lines.tolist(),planes=planes)
        json.dumps(result,allow_nan=False)
        return result

    return add,finish


def _gated(request,dt,storage,*,planes,wavelengths_nm,gates=None):
    shape = request["shape"]
    _validate_planes(planes,shape)
    windows = _windows(wavelengths_nm,gates,request["steps"],dt)
    receivers = [_projection(request,planes,dt,wavelengths_nm,storage,f"gate{i}_")
                 for i in range(len(windows))]
    def sample(step,i,f):
        for (start,stop),(add,_) in zip(windows,receivers):
            if start<=step<stop:
                add(step,i,f)

    def finish():
        return dict(phase="exp(-iwt)",time_origin="pulse_start",
                    gates=[dict(done(),indices=g) for g,(_,done) in zip(windows,receivers)])

    return sample,finish


def project_train(streams, *, readouts):
    """Yield one pulse at a time, sharing each raw sample across named readouts."""
    import numpy as np
    if (not isinstance(readouts,dict) or not readouts or
            any(not isinstance(k,str) or not k for k in readouts)):
        raise ValueError("supply named spectral readouts")
    cursor = 0
    for stream in streams:
        header = json.loads(np.load(stream,allow_pickle=False).item())
        lo,hi = header["start"],header["stop"]
        if cursor==0:
            schedule = header["schedule"]
            case = schedule["request"]
            steps = case["steps"]
            total = steps*len(schedule["pulses"])
            planes = case["plane_readout"]["planes"]
            geometry = {k:case[k] for k in ("source","pitch_nm","shape","steps")}
            dt = case["courant"]*(case["pitch_nm"]*1e-9)/C
        if (header["schema"]!="yee-train-planes-1" or schedule!=header["schedule"]
                or type(lo)!=int or type(hi)!=int or lo!=cursor or not lo<hi<=total):
            raise ValueError("inconsistent train or nonconsecutive plane segments")
        for position in range(lo,hi):
            pulse,step = divmod(position,steps)
            if step==0:
                receivers = {k:_gated(geometry,dt,None,planes=planes,**spec)
                             for k,spec in readouts.items()}
            for i in range(len(planes)):
                fields = np.load(stream,allow_pickle=False)
                for sample,_ in receivers.values():
                    sample(step,i,fields)
            if step+1==steps:
                yield dict(pulse_index=pulse,schedule=schedule,
                           readouts={k:finish() for k,(_,finish) in receivers.items()})
        if stream.read(1):
            raise ValueError("unexpected data after train segment")
        cursor = hi
    if not cursor or cursor!=total:
        raise ValueError("incomplete train archive")


def directions(maps, *, index):
    """Split projected tangential spectra in a homogeneous lossless dielectric."""
    import numpy as np
    if type(index) not in (int,float) or not math.isfinite(index) or index<=0:
        raise ValueError("supply a real positive refractive index")
    dx = maps["request"]["pitch_nm"]*1e-9
    result = dict(index=index,pitch_nm=maps["request"]["pitch_nm"],planes=[])
    for p in maps["planes"]:
        def transform(key):
            pairs = np.asarray(p[key])
            return np.fft.fft2(pairs[...,0]+1j*pairs[...,1],norm="ortho")
        E,H = transform("E_V_s_m"),transform("H_A_s_m")
        ku,kv = [np.fft.fftfreq(n,dx) for n in E.shape[-2:]]
        u,v = np.meshgrid(ku,kv,indexing="ij")
        r = np.hypot(u,v)
        a,b = u/np.where(r,r,1),v/np.where(r,r,1)
        a[r==0] = 1
        rows = []
        plane = {key:p[key] for key in ("axis","index","basis")}
        result["planes"].append(dict(plane,u_cycles_m=ku.tolist(),v_cycles_m=kv.tolist(),lines=rows))
        for line,wavelength in enumerate(maps["wavelengths_nm"]):
            # TE = (-b,a), TM tangent = (a,b). H rotated to (Hv,-Hu).
            eu,ev = E[line]
            hu,hv = H[line]
            k = index/(wavelength*1e-9)
            valid = r<k
            cosine = np.sqrt(1-(r[valid]/k)**2)
            adm = index/(MU*C)*np.stack((cosine,1/cosine))
            e = np.stack((a*ev-b*eu,a*eu+b*ev))[:,valid]
            g = np.stack((-b*hv-a*hu,a*hv-b*hu))[:,valid]
            other = (eu*hv.conj()-ev*hu.conj()).real[~valid]
            row = dict(wavelength_nm=wavelength,propagating=valid.tolist(),
                       unresolved_J_Hz=float(2*dx**2*other.sum()))
            for name,sign in (("forward",1),("backward",-1)):
                field = np.zeros((2,*r.shape),complex)
                field[:,valid] = (e+sign*g/adm)/2
                flux = np.zeros_like(field.real)
                flux[:,valid] = 2*dx**2*adm*abs(field[:,valid])**2
                row[name] = dict(E_V_s_m=np.stack((field.real,field.imag),axis=-1).tolist(),
                                 bins_J_Hz=flux.tolist(),total_J_Hz=float(flux.sum()))
            rows.append(row)
    json.dumps(result,allow_nan=False)
    return result


def advance(request, *, resume=None, stop_step=None, output=None):
    """Run a prefix to a caller-owned binary stream, or finish a saved solve."""
    return _solve(**request,checkpoint=_checkpoint(request,resume,stop_step,output))


def _checkpoint(request,resume,stop_step,output):
    import hashlib
    if stop_step is not None:
        if type(stop_step)!=int or not 0<stop_step<request["steps"] or output is None:
            raise ValueError("an intermediate step requires a binary output stream")
    elif output is not None:
        raise ValueError("omit output to finish a solve")
    if any(stream is not None and not hasattr(stream,method)
           for stream,method in [(resume,"read"),(output,"write")]):
        raise ValueError("supply binary file objects")
    payload = json.dumps(request,sort_keys=True,allow_nan=False,separators=(",",":"))
    digest = hashlib.sha256(payload.encode()).hexdigest()
    return digest,resume,stop_step,output


def _solve(*, source, shape, pitch_nm, courant, steps, cells, drives, probes, save_fields=False,
           vacuum_padding=None, absorber=None, wavelengths_nm=None, nodes=24, heat=None, block_x=None,
           disk=False, plane_readout=None, checkpoint=None, observe=None, refresh=None, source_steps=(), snapshot=None, plane_stream=None):
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency",package="numpy")

    def real(x):
        return type(x) in (int,float) and math.isfinite(x)

    if (not isinstance(source,str) or not source.strip() or len(shape)!=3
            or any(type(n)!=int or n<2 for n in shape)
            or not real(pitch_nm) or pitch_nm<=0 or not real(courant)
            or not 0<courant<1/math.sqrt(3) or type(steps)!=int or steps<1
            or type(save_fields)!=bool or not drives):
        raise ValueError("require xyz box, positive pitch and steps, stable Courant number and drives")
    dx = pitch_nm*1e-9
    dt = courant*dx/C

    spectra = {}
    if plane_readout is not None:
        if observe is not None:
            raise ValueError("omit plane_readout for raw archives")
        geometry = dict(source=source,pitch_nm=pitch_nm,shape=shape,steps=steps)
        sample,finish = _gated(geometry,dt,spectra,**plane_readout)
        endpoints = {}

        def observe(step,e,h,pad,dt):
            for i,f in _samples(plane_readout["planes"],geometry["shape"],endpoints,e,h,pad):
                if plane_stream is not None:
                    np.save(plane_stream,f,allow_pickle=False)
                sample(step,i,f)
    region = shape
    pad = 0
    if absorber is not None:
        if (vacuum_padding is not None or not isinstance(absorber,dict)
                or set(absorber)-{"method"}!={"layers","strength"} or type(absorber["layers"])!=int
                or absorber["layers"]<1 or not real(absorber["strength"]) or absorber["strength"]<=0):
            raise ValueError("use either vacuum_padding or absorber with positive layers and strength")
        if absorber.get("method","graded") not in ("graded","pml"):
            raise ValueError("absorber method must be graded or pml")
        pad = absorber["layers"]
        shape = [n+2*pad for n in region]
    elif vacuum_padding is not None:
        if type(vacuum_padding)!=int or vacuum_padding<1:
            raise ValueError("vacuum_padding must be a positive cell count")
        pad = vacuum_padding
        shape = [n+2*pad for n in region]

    if block_x is not None and (type(block_x)!=int or block_x<1):
        raise ValueError("block_x must be a positive slab width")
    width = block_x or (shape[0]+1)

    def slabs(n):
        for x in range(0,n,width):
            yield slice(x,min(n,x+width))

    if type(disk)!=bool or (disk and block_x is None):
        raise ValueError("disk requires a boolean and an explicit block_x when enabled")

    def volume(dims):
        if not disk:
            return np.zeros(dims)
        import os
        from tempfile import TemporaryFile
        with TemporaryFile() as f:
            size = math.prod(dims)*8
            if hasattr(os,"posix_fallocate"):
                os.posix_fallocate(f.fileno(),0,size)
            else:
                # Write through once to catch insufficient space before mapping.
                chunk = bytes(min(size,1<<20))
                for offset in range(0,size,len(chunk)):
                    f.write(chunk[:size-offset])
                f.flush()
            return np.memmap(f,mode="r+",dtype=np.float64,shape=tuple(dims))

    def location(ijk,axis=None):
        if (len(ijk)!=3 or any(type(i)!=int or not (0 if axis is None or j==axis else 1)<=i<n
                                for j,(i,n) in enumerate(zip(ijk,region)))):
            raise ValueError("require a voxel or an electric edge away from tangential PEC walls")
        return tuple(x+pad for x in ijk)

    if vacuum_padding is not None:
        # One full leapfrog step expands edge index support by at most
        # one in each direction. Leave an extra cell for the terminal curl.
        for drive in drives:
            key = location(drive["ijk"])
            start = next((t for t,x in enumerate(drive["J_A_m2"]) if x),steps)
            reach = steps-start
            if any(min(x,n-x)<reach+1 for x,n in zip(key,shape)):
                raise ValueError("increase vacuum_padding to isolate the entire pulse from the walls")
    er,sigma = volume(shape),volume(shape)
    er.fill(1.)
    occupied = set()
    for cell in cells:
        if set(cell)-{"lorentz"}!={"ijk","epsilon_r","sigma_S_m"}:
            raise ValueError("specify cell ijk, epsilon_r and sigma_S_m")
        key = location(cell["ijk"])
        r,s = cell["epsilon_r"],cell["sigma_S_m"]
        if key in occupied or not real(r) or r<1 or not real(s) or s<0:
            raise ValueError("use distinct cells, epsilon_r >= 1 and passive conductivity")
        occupied.add(key)
        er[key],sigma[key] = r,s

    def edges(entries,drive):
        for row in entries:
            if (set(row)!=({"axis","ijk","J_A_m2"} if drive else {"axis","ijk"})
                    or row["axis"] not in ("x","y","z")):
                raise ValueError("supply axis and lower edge node, plus half-step drive samples")
            axis = "xyz".index(row["axis"])
            key = location(row["ijk"],axis)
            if drive and (len(row["J_A_m2"])!=steps or not all(map(real,row["J_A_m2"]))):
                raise ValueError("require one finite free current density per time step")
            yield axis,key

    active = list(edges(drives,True))
    monitors = list(edges(probes,False))
    axes = range(3)
    e = [volume([n+(i!=j) for j,n in enumerate(shape)]) for i in axes]
    h = [volume([n+(i==j) for j,n in enumerate(shape)]) for i in axes]
    inside = [tuple(slice(None) if i==j else slice(1,-1) for j in axes) for i in axes]

    def average(array,i):
        for j in axes:
            if j==i:
                continue
            lo,hi = [tuple(s if k==j else slice(None) for k in axes)
                     for s in (slice(None,-1),slice(1,None))]
            array = .5*(array[lo]+array[hi])
        return array

    def coefficient(data,i,factor):
        out = volume(e[i][inside[i]].shape)
        for slab in slabs(len(out)):
            out[slab] = factor*average(data[slab.start:slab.stop+(i!=0)],i)
        return out

    eps = [coefficient(er,i,EPS) for i in axes]
    conductance = [coefficient(sigma,i,1.) for i in axes]

    # Matched electric and magnetic rates sampled at their own Yee sites.
    # Zero at the cut, so no edge of a material voxel sees artificial loss.
    sponge = 0.
    pml = bool(absorber and absorber.get("method")=="pml")
    graded = absorber and not pml
    if graded:
        def profile(dims):
            rate = volume(dims)
            for j,(n,m) in enumerate(zip(shape,dims)):
                x = np.arange(m)+.5*(n+1-m)
                depth = np.maximum(0.,1-np.minimum(x,n-x)/pad)
                rate += depth.reshape([m if k==j else 1 for k in axes])**3
            rate *= absorber["strength"]*C/(pad*dx)
            return rate

        rates_e = [profile(e[i].shape)[inside[i]] for i in axes]
        rates_h = [profile(a.shape) for a in h]
        for i in axes:
            rates_e[i] *= EPS
            conductance[i] += rates_e[i]

    # One independent polarization per contributing cell, edge and pole.
    # Eliminate the midpoint velocity from Ampere before updating E.
    poles = [[] for _ in axes]
    for index,cell in enumerate(cells):
        for number,pole in enumerate(cell.get("lorentz",[])):
            if set(pole)!={"omega_rad_s","gamma_s_inv","delta_epsilon"}:
                raise ValueError("expected Lorentz frequency, damping and strength")
            w,g,r = (pole[k] for k in ("omega_rad_s","gamma_s_inv","delta_epsilon"))
            if not all(map(real,(w,g,r))) or w<=0 or g<0 or r<=0:
                raise ValueError("require positive resonance and strength, nonnegative damping")
            origin = location(cell["ijk"])
            for i in axes:
                for shifts in product(*[(0,) if j==i else (0,1) for j in axes]):
                    key = tuple(x+y-(j!=i) for j,(x,y) in enumerate(zip(origin,shifts)))
                    if all(0<=x<n for x,n in zip(key,eps[i].shape)):
                        poles[i].append((key,index,w,g,r,number))
    oscillators = {}
    for i,rows in enumerate(poles):
        if not rows:
            continue
        keys,indices,w,g,r,_ = zip(*rows)
        keys = tuple(np.asarray(keys).T)
        w,g,r = (np.asarray(x,dtype=float) for x in (w,g,r))
        strength = EPS*r*w**2
        denominator = 1+g*dt/2+(w*dt/2)**2
        coupling = dt*.5*strength/denominator
        np.add.at(conductance[i],keys,coupling/4)
        oscillators[i] = (keys,np.asarray(indices),w,g,strength,denominator,coupling,
                          np.zeros(len(rows)),np.zeros(len(rows)))
    damping = np.zeros(len(cells))
    stored = np.zeros(len(cells))

    if heat is not None:
        if (not cells or not isinstance(heat,dict) or set(heat)-{"clock"}!={"origin_m","end_steps","fractions"}
                or len(heat["origin_m"])!=3 or not all(map(real,heat["origin_m"]))
                or len(heat["fractions"])!=len(cells)
                or any(not real(f) or not 0<=f<=1 for f in heat["fractions"])):
            raise ValueError("require bench origin and one thermal fraction per material voxel")
        ends = heat["end_steps"]
        if (not ends or ends[-1]!=steps or any(type(k)!=int or k<=j for j,k in zip([0]+ends,ends))):
            raise ValueError("use strictly increasing positive heat endpoints through steps")
        material_steps = set(ends)
        if (any(type(k)!=int or not 0<k<steps for k in source_steps)
                or any(a>=b for a,b in zip(source_steps,source_steps[1:]))):
            raise ValueError("source_steps must increase strictly inside the pulse")
        ends = sorted(material_steps.union(source_steps))
        if "clock" in heat:
            clock = heat["clock"]
            if not isinstance(clock,dict) or set(clock)!={"times_s","pulse_starts_s"}:
                raise ValueError("require thermal times_s and pulse_starts_s")
            ticks,starts = clock["times_s"],clock["pulse_starts_s"]
            if (len(ticks)<2 or not starts or not all(map(real,ticks)) or not all(map(real,starts))
                    or any(b<=a for a,b in zip(ticks,ticks[1:]))
                    or starts[0]<ticks[0] or ticks[-1]-starts[-1]<steps*dt
                    or any(b-a<steps*dt for a,b in zip(starts,starts[1:]))):
                raise ValueError("cover complete, separate pulses on an increasing thermal clock")
        xyz = np.array([c["ijk"] for c in cells])
        start = xyz.min(axis=0)
        extent = xyz.max(axis=0)-start+1
        thermal = dict(frame="bench",origin_m=(heat["origin_m"]+start*dx).tolist(),
                       shape=extent.tolist(),spacing_m=[dx]*3)
        ids_heat = np.ravel_multi_index((xyz-start).T,extent,order="F")
        sites = tuple((xyz+pad).T)
        times = [0.]+[k*dt for k in ends]
        generation = []
        previous = np.zeros(len(cells))

    # Stretch each partial derivative independently. Store two convolution
    # histories per component only where the corresponding axis is damped.
    memories = {}
    bands = {}
    if pml:
        scale = .5*courant*absorber["strength"]/pad
        for kind,targets in (("h",h),("e",eps)):
            for i,target in enumerate(targets):
                for axis,n in enumerate(target.shape):
                    if i==axis:
                        continue
                    offset = .5 if kind=="h" else 1.
                    depth = np.maximum(0.,1-(np.minimum(np.arange(n),np.arange(n)[::-1])+offset)/pad)
                    count = pad-(kind=="e")
                    if not count:
                        continue
                    # Pack all pieces of both strips into one file per derivative.
                    dims = list(target.shape)
                    dims[axis] = 2*count
                    pool = volume(dims).reshape(-1)
                    offset = 0
                    for slab in slabs(len(target)):
                        for a,b in ((0,count),(n-count,n)):
                            if axis==0:
                                a,b = max(a,slab.start),min(b,slab.stop)
                                if a>=b:
                                    continue
                            key = [slice(None)]*3
                            base = slab.start if axis==0 else 0
                            key[axis] = slice(a-base,b-base)
                            key = tuple(key)
                            piece = target[slab][key]
                            memory = pool[offset:offset+piece.size].reshape(piece.shape)
                            offset += piece.size
                            rate = scale*depth[a:b].reshape([b-a if j==axis else 1 for j in axes])**3
                            memories[f"{kind}{i}_{axis}_{slab.start}_{a}"] = memory
                            bands.setdefault((kind,i,slab.start,axis),[]).append((key,rate,memory))

    def stretch(kind,i,slab,field):
        # Evaluate psi' = -rate*(psi + derivative) by implicit midpoint.
        # Keep the raw curl for the signed work of the added currents.
        extra = np.zeros_like((h if kind=="h" else eps)[i][slab])
        for axis,component,sign in (((i+1)%3,(i+2)%3,1),((i+2)%3,(i+1)%3,-1)):
            rows = bands.get((kind,i,slab.start,axis))
            if not rows:
                continue
            a = field[component][slab.start:slab.stop+(axis==0)]
            for key,rate,memory in rows:
                span = list(key)
                span[axis] = slice(key[axis].start,key[axis].stop+1)
                derivative = np.diff(a[tuple(span)],axis=axis)/dx
                mid = (memory-rate*derivative)/(1+rate)
                memory[:] = 2*mid-memory
                extra[key] += sign*mid
        return extra

    def curl(field,i,slab=None):
        j,k = (i+1)%3,(i+2)%3

        def diff(a,axis):
            # A derivative along x reads one extra plane on the right.
            if slab is not None:
                a = a[slab.start:slab.stop+(axis==0)]
            return np.diff(a,axis=axis)

        return (diff(field[k],j)-diff(field[j],k))/dx

    inner_h = [h[i][tuple(slice(1,-1) if i==j else slice(None) for j in axes)] for i in axes]
    work = 0.
    loss = volume(shape)
    midpoints = [volume(a.shape) for a in e] if disk else None
    history = [[] for _ in probes]
    first,stop = 0,steps
    changes = []
    schema = "yee3d-train-1" if snapshot else "yee3d-1"
    if checkpoint:
        digest,resume,stop_step,output = checkpoint
        stop = stop_step or steps
        arrays = {"loss":loss,"damping":damping,**memories,**spectra}
        for i in axes:
            arrays[f"e{i}"],arrays[f"h{i}"] = e[i],h[i]
            if i in oscillators:
                arrays[f"p{i}"],arrays[f"v{i}"] = oscillators[i][-2:]
        if heat is not None:
            arrays["previous"] = previous
        if resume is not None:
            with np.load(resume,allow_pickle=False) as archive:
                if archive["schema"].item()!=schema or archive["digest"].item()!=digest:
                    raise ValueError("checkpoint version or request mismatch")
                if snapshot:
                    changes = json.loads(archive["train"].item())["changes"]
                first = archive["step"].item()
                if type(first)!=int or not 0<first<stop:
                    raise ValueError("advance beyond the checkpoint step")

                def read(name,dims):
                    a = archive[name]
                    if a.shape!=dims or a.dtype!=np.float64 or not np.isfinite(a).all():
                        raise ValueError("invalid checkpoint array "+name)
                    return a

                for name,target in arrays.items():
                    if disk and isinstance(target,np.memmap):
                        # Our contiguous float64 volumes use simple v1 NPY headers.
                        fmt = np.lib.format
                        with archive.zip.open(name+".npy") as member:
                            if fmt.read_magic(member)!=(1,0):
                                raise ValueError("expected v1 checkpoint array")
                            dims,fortran,dtype = fmt.read_array_header_1_0(member)
                            if dims!=target.shape or fortran or dtype!=target.dtype:
                                raise ValueError("invalid checkpoint volume "+name)
                            for s in slabs(len(target)):
                                tile = target[s]
                                if member.readinto(tile)!=tile.nbytes or not np.isfinite(tile).all():
                                    raise ValueError("invalid checkpoint slab "+name)
                    else:
                        target[:] = read(name,target.shape)
                work,sponge = read("budget",(2,))
                history = read("history",(len(probes),first)).tolist()
                if heat is not None:
                    count = sum(k<=first for k in ends)
                    generation = read("generation",(count,int(extent.prod()))).tolist()

    # Assign edge-local currents and pole states once to their owning slabs.
    sources = {}
    for index,(i,key) in enumerate(active):
        x,y,z = (x-(j!=i) for j,x in enumerate(key))
        sources.setdefault((i,x//width),[]).append((index,(x%width,y,z)))
    groups = {}
    for i,(keys,*_) in oscillators.items():
        for index,b in enumerate(keys[0]//width):
            groups.setdefault((i,b),[]).append(index)
    for (i,b),indices in groups.items():
        x,y,z = oscillators[i][0]
        groups[i,b] = (indices,(x[indices]%width,y[indices],z[indices]))

    if observe is not None:
        observe(first,e,None,pad,dt)
    def switch(updated,restoring=False):
        # At the jump D and oscillator state are continuous. Include the
        # staggered magnetic cross term in the external modulation work.
        for cell in updated:
            r,s = cell["epsilon_r"],cell["sigma_S_m"]
            if not real(r) or not real(s) or r<1 or s<0:
                raise ValueError("temperature law left passive material domain")
            key = location(cell["ijk"])
            er[key],sigma[key] = r,s
        change = 0.
        for i in axes:
            for slab in slabs(len(h[i])):
                change += dt*np.sum(h[i][slab]*curl(e,i,slab))
        for i in axes:
            for slab in slabs(len(eps[i])):
                region_slice = slice(slab.start,slab.stop+(i!=0))
                new = EPS*average(er[region_slice],i)
                field = e[i][inside[i]][slab]
                displacement = field*eps[i][slab]
                before = field.copy()
                if not restoring:
                    field *= eps[i][slab]/new
                change += np.sum(displacement*(field-before))
                eps[i][slab] = new
                conductance[i][slab] = average(sigma[region_slice],i)
                if graded:
                    conductance[i][slab] += rates_e[i][slab]
            if i in oscillators:
                keys,ids,w,g,strength,denominator,coupling,p,v = oscillators[i]
                # Polarization and velocity survive the jump. The energy
                # metric changes, with a quarter edge share per cell.
                old_energy = (v**2+(w*p)**2)/strength
                params = [updated[index]["lorentz"][number] for _,index,_,_,_,number in poles[i]]
                w[:] = [row["omega_rad_s"] for row in params]
                g[:] = [row["gamma_s_inv"] for row in params]
                r = np.array([row["delta_epsilon"] for row in params])
                if (not np.all(np.isfinite([w,g,r])) or np.any(w<=0)
                        or np.any(g<0) or np.any(r<=0)):
                    raise ValueError("temperature law left passive Lorentz domain")
                strength[:] = EPS*r*w**2
                denominator[:] = 1+g*dt/2+(w*dt/2)**2
                coupling[:] = dt*.5*strength/denominator
                change += np.sum((v**2+(w*p)**2)/strength-old_energy)/4
                np.add.at(conductance[i],keys,coupling/4)
        for i in axes:
            for slab in slabs(len(h[i])):
                change -= dt*np.sum(h[i][slab]*curl(e,i,slab))
        return float(change*dx**3/2)

    if changes:
        # Saved E, P and V already belong to the post-jump material.
        switch(changes[-1]["cells"],restoring=True)
    sampled = np.zeros(len(drives))
    for step in range(first,stop):
        for i in axes:
            for slab in slabs(len(h[i])):
                local = h[i][slab]
                if pml:
                    extra = stretch("h",i,slab,e)
                    change = -dt/MU*(curl(e,i,slab)+extra)
                    sponge += np.sum(extra*(local+.5*change))
                    local += change
                elif graded:
                    rate = rates_h[i][slab]
                    change = -dt*(curl(e,i,slab)/MU+rate*local)/(1+.5*dt*rate)
                    sponge += MU*np.sum(rate*(local+.5*change)**2)
                    local += change
                else:
                    local -= dt/MU*curl(e,i,slab)
        for i in axes:
            # Only this component's midpoint is needed for four-edge averaging.
            field = midpoints[i] if disk else np.zeros_like(e[i])
            for b,slab in enumerate(slabs(len(eps[i]))):
                rhs = curl(inner_h,i,slab)
                if pml:
                    extra = stretch("e",i,slab,inner_h)
                    rhs += extra
                currents = sources.get((i,b),())
                for index,key in currents:
                    rhs[key] -= drives[index]["J_A_m2"][step]
                old = e[i][inside[i]][slab]
                group = groups.get((i,b))
                if group:
                    indices,keys = group
                    _,ids,w,g,strength,denominator,coupling,p,v = oscillators[i]
                    free = (v[indices]-dt*.5*w[indices]**2*p[indices])/denominator[indices]
                    np.add.at(rhs,keys,-free/4)
                cond = conductance[i][slab]
                delta = dt*(rhs-cond*old)/(eps[i][slab]+dt*.5*cond)
                mid = field[inside[i]][slab]
                mid[:] = old+.5*delta
                if group:
                    current = free+coupling[indices]*mid[keys]
                    p[indices] += dt*current
                    v[indices] = 2*current-v[indices]
                    np.add.at(damping,ids[indices],dt*dx**3*g[indices]*current**2/(4*strength[indices]))
                if pml:
                    sponge -= np.sum(extra*mid)
                elif graded:
                    sponge += np.sum(rates_e[i][slab]*mid**2)
                for index,key in currents:
                    sampled[index] = mid[key]
                old += delta
            for slab in slabs(len(loss)):
                squared = average(field[slab.start:slab.stop+(i!=0)]**2,i)
                if refresh is not None:
                    squared *= sigma[slab]
                loss[slab] += squared
            del field,mid,delta,rhs
        if observe is not None:
            observe(step,e,h,pad,dt)
        if heat is not None and step+1==ends[len(generation)]:
            cumulative = loss[sites]*(sigma[sites] if refresh is None else 1.)*dt*dx**3+damping
            duration = times[len(generation)+1]-times[len(generation)]
            density = np.zeros(int(extent.prod()))
            density[ids_heat] = (cumulative-previous)*heat["fractions"]/(duration*dx**3)
            generation.append(density.tolist())
            previous[:] = cumulative
            if refresh is not None:
                j = len(generation)
                updated = refresh(thermal,times[j-1],times[j],density)
                if updated is None:
                    return dict(status="temperature_out_of_range",completed_steps=step+1,
                                heat_J=float(previous@heat["fractions"]),changes=changes)
                if step+1<steps and step+1 in material_steps:
                    energy = switch(updated)
                    if plane_readout is not None:
                        # New left endpoint for the next midpoint, after the D-preserving jump.
                        observe(step+1,e,None,pad,dt)
                    changes.append(dict(step=step+1,modulation_J=energy,cells=updated))
        work -= sum(row["J_A_m2"][step]*value for value,row in zip(sampled,drives))*dt*dx**3
        for trace,(i,key) in zip(history,monitors):
            trace.append(float(e[i][key]))

    if stop<steps:
        arrays.update(budget=np.array([work,sponge]),history=np.asarray(history).reshape(len(probes),stop))
        if heat is not None:
            arrays["generation"] = np.asarray(generation).reshape(len(generation),int(extent.prod()))
        if not all(np.isfinite(a[s]).all() for a in arrays.values() for s in slabs(len(a))):
            raise ValueError("nonfinite checkpoint")
        if snapshot:
            arrays["train"] = json.dumps(snapshot(changes),allow_nan=False)
        np.savez(output,schema=schema,digest=digest,step=stop,**arrays)
        return dict(status="paused",source=source,completed_steps=stop,time_s=stop*dt,
                    request_sha256=digest)

    for slab in slabs(len(loss)):
        loss[slab] *= (sigma[slab] if refresh is None else 1.)*dt*dx**3
    # Discrete magnetic square minus the leapfrog cross term. The
    # second factor is a loss-free prediction even inside the absorber.
    electric = sum(np.sum(eps[i][s]*e[i][inside[i]][s]**2)
                   for i in axes for s in slabs(len(eps[i])))*dx**3/2
    magnetic = sum(np.sum(h[i][s]*(h[i][s]-dt/MU*curl(e,i,s)))
                   for i in axes for s in slabs(len(h[i])))*MU*dx**3/2
    for keys,ids,w,g,strength,denominator,coupling,p,v in oscillators.values():
        np.add.at(stored,ids,dx**3*(v**2+(w*p)**2)/(8*strength))
    material = float(stored.sum())
    total = float(loss.sum()+damping.sum())
    records = []
    for i,cell in enumerate(cells):
        ohmic = float(loss[location(cell["ijk"])])
        records.append(dict(cell,ohmic_J=ohmic,damping_J=float(damping[i]),
                            oscillator_J=float(stored[i]),dissipated_J=ohmic+float(damping[i])))
    result = dict(source=source,status="computed",boundary="PEC",shape=shape,pitch_nm=pitch_nm,
                  steps=steps,dt_s=dt,probes=[dict(p,E_V_m=trace) for p,trace in zip(probes,history)],
                  cells=records,oscillator_J=material,
                  work_J=float(work),dissipated_J=total,stored_J=float(electric+magnetic+material),
                  balance_J=float(work-total-electric-magnetic-material))
    if plane_readout is not None:
        result["plane_spectrum"] = finish()
    if refresh is not None:
        energy = sum(change["modulation_J"] for change in changes)
        result.update(changes=changes,modulation_J=energy,balance_J=result["balance_J"]+energy)
    if pad:
        window = tuple(slice(pad,pad+n) for n in region)
        inside_energy = 0.
        for i in axes:
            # Split each edge equally among its four cells and each
            # magnetic face between two cells. The cut can cross vacuum.
            for s in slabs(region[0]):
                a,b = pad+s.start,pad+s.stop
                tile = (slice(a,b),*window[1:])
                local = (slice(0,b-a),*window[1:])
                inside_energy += EPS*np.sum(er[tile]*average(e[i][a:b+(i!=0)]**2,i)[local])
                faces = slice(a,b+(i==0))
                term = h[i][faces]*(h[i][faces]-dt/MU*curl(e,i,faces))
                other = tuple(slice(t.start+(j==i),t.stop+(j==i)) for j,t in enumerate(local))
                inside_energy += MU*.5*np.sum(term[local]+term[other])
        local = float(inside_energy*dx**3/2)+material
        result.update(boundary="causal_vacuum",vacuum_padding=pad,shape=region,
                      computational_shape=shape,region_stored_J=local,
                      outside_stored_J=result["stored_J"]-local)
        if absorber:
            result.pop("vacuum_padding")
            removed = float(sponge*dt*dx**3)
            result.update(boundary="convolution_pml" if pml else "graded_absorber",absorber=absorber,absorber_J=removed,
                          balance_J=result["balance_J"]-removed)
        def crop(field):
            return field[tuple(slice(pad,n-pad) for n in field.shape)]
        e,h = [[crop(a) for a in field] for field in (e,h)]
    if save_fields:
        result.update(E_V_m=[x.tolist() for x in e],H_A_m=[x.tolist() for x in h])
    if heat is not None:
        count = 1
        if "clock" in heat:
            # Keep optical bins relative to the pulse. Adding a femtosecond
            # to a large absolute time could erase entire bins.
            count = len(starts)
            energy_density = np.zeros((len(ticks)-1,int(extent.prod())))
            j = 0
            for start_s in starts:
                for a,b,row in zip(times,times[1:],generation):
                    while ticks[j+1]-start_s<=a:
                        j += 1
                    while True:
                        end = ticks[j+1]-start_s
                        overlap = min(end,b)-max(ticks[j]-start_s,a)
                        energy_density[j] += np.asarray(row)*overlap
                        if end>=b:
                            break
                        j += 1
            generation = (energy_density/np.diff(ticks)[:,None]).tolist()
            times = ticks
        log = dict(source=source,frame="bench",times_s=times,law="hold",generation_W_m3=generation)
        result["heat"] = dict(grid=thermal,generation_history=dict(optical=log),
                              heat_J=count*float(previous@heat["fractions"]),fractions=heat["fractions"])
        if "clock" in heat:
            result["heat"].update(pulse_starts_s=starts,single_pulse_J=result["heat"]["heat_J"]/count)
    if wavelengths_nm is not None:
        if not pad:
            raise ValueError("infinite lattice comparison requires an open boundary")
        from .yee_spectrum import compare
        model = dict(pitch_nm=pitch_nm, steps=steps, cells=cells, probes=probes, drives=drives)
        result["spectrum"] = list(compare(model,result,wavelengths_nm,nodes))
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
