"""Finite thermal window for incoherent focused lines on one planar stack."""
from math import prod, isfinite

from .focus_feedback import deform
from .focus_loss import solve


def _registration(np, case, grid, depth=0.):
    shape = grid["shape"]
    if (grid["frame"]!="bench" or "generation_W_m3" in grid or len(shape)!=3
            or any(type(n)!=int or n<1 for n in shape)):
        raise ValueError("supply a positive Cartesian bench grid without generation")
    origin, spacing = (np.asarray(grid[key],float)*1e9 for key in ("origin_m","spacing_m"))
    if (origin.shape!=(3,) or spacing.shape!=(3,) or not np.isfinite([origin,spacing]).all()
            or min(spacing)<=0):
        raise ValueError("invalid thermal box")
    low = origin+np.indices(shape).reshape(3,-1,order="F").T*spacing
    high = low+spacing
    weights, parts = [],[]
    top = -depth
    for layer in case["support_layers"]:
        bottom = top-layer["thickness_nm"]
        z0,z1 = np.maximum(low[:,2],bottom),np.minimum(high[:,2],top)
        ids = np.flatnonzero(z1>z0)
        if not len(ids) or bottom<origin[2]-1e-9 or top>max(high[:,2])+1e-9:
            raise ValueError("grid must span stack depth")
        centers = low[ids]+spacing/2
        centers[:,2] = (z0[ids]+z1[ids])/2
        volume = (z1[ids]-z0[ids])*prod(spacing[:2])*1e-27
        parts.append((ids,centers.tolist(),volume))
        weights.append(np.bincount(ids,weights=volume/volume.sum(),minlength=len(low)))
        top = bottom
    for cell in case.get("cells",[]):
        p = case["pitch_nm"]
        c = np.asarray(cell["center_nm"],float)
        size = np.maximum(0,np.minimum(high,c+p/2)-np.maximum(low,c-p/2))
        fraction = np.prod(size/p,axis=1)
        if not abs(fraction.sum()-1)<1e-10:
            raise ValueError("grid must contain every reference cube")
        weights.append(fraction)
    return parts,np.array(weights)


def _materials(case,line_laws,reference_K,valid_K):
    """Resolve wavelength planes once per distinct table before iteration."""
    import json
    from .volume_feedback import _planes
    cache = {}

    def resolve(index,wave,slope):
        if not isinstance(index,dict):
            return index
        if set(index)!={"thermal_index"} or slope is not None:
            raise ValueError("use thermal_index alone without slope for that component")
        table = index["thermal_index"]
        key = (wave,json.dumps(table,sort_keys=True,allow_nan=False))
        if key not in cache:
            at = _planes(table,wave,*valid_K)
            cache[key] = lambda rise: at(reference_K+rise)
        return cache[key]

    cases = []
    for c,laws in zip(case,line_laws):
        wave = c["wavelength_nm"]
        result = c.copy()
        i = 0
        for group in ("support_layers","cells"):
            if group not in c:
                continue
            rows = []
            for row in c[group]:
                law = laws[i]
                slope = law.get("dn_dK")
                r = dict(row,n=resolve(row["n"],wave,slope))
                if group=="support_layers":
                    r["n_z"] = resolve(row.get("n_z",row["n"]),wave,law.get("dn_z_dK",slope))
                rows.append(r)
                i += 1
            result[group] = rows
        cases.append(result)
    return cases


def _step(*,case,source,grid,reference_K,valid_K,line_laws,tolerance_K,power_tolerance_W,
           max_steps=20,relaxation=1,mechanics=None,interval=None,local_columns=False,membrane=None,
           finite_support=None,voxel_backing=None):
    """Map layer midpoint density and integrated cube losses to Physics, x fastest."""
    try:
        import numpy as np
        from os_physics import solve as physics
    except ImportError as exc:
        return dict(status="missing_dependency",requires=[exc.name])
    if (not isinstance(source,str) or not source.strip() or not case
            or not 0<valid_K[0]<=reference_K<=valid_K[1]<float("inf")
            or not 0<tolerance_K<float("inf") or not 0<power_tolerance_W<float("inf")
            or type(max_steps)!=int or max_steps<1 or not 0<relaxation<=1):
        raise ValueError("require provenance, temperature domain and positive solver settings")

    def geometry(c):
        return ([x["thickness_nm"] for x in c["support_layers"]],
                [x["center_nm"] for x in c.get("cells",[])],c.get("pitch_nm"))

    if finite_support is not None:
        from .focus_membrane import support
        count = len(finite_support["line_indices"][0]) if finite_support["line_indices"] else 0
        if not count or local_columns:
            raise ValueError("supply support materials without local_columns")
    if membrane is not None:
        from .focus_membrane import expand
        prefix = line_laws if finite_support is None else [r[:-count] for r in line_laws]
        case,profiles,sites = expand(case,prefix,**membrane)
        if finite_support is not None:
            profiles = [p+r[-count:] for p,r in zip(profiles,line_laws)]
        line_laws = profiles
    if finite_support is not None:
        case,line_laws,base = support(case,line_laws,**finite_support)
    if len(case)!=len(line_laws) or any(geometry(c)!=geometry(case[0]) for c in case):
        raise ValueError("supply common ordered geometry and one law list per line")
    depth = 0.
    if voxel_backing is not None:
        from .focus_membrane import backing, shift_origin
        if local_columns:
            raise ValueError("use voxel_backing without local_columns")
        case,line_laws,back_sites,depth = backing(case,line_laws,**voxel_backing)
    parts,weights = _registration(np,case[0],grid,depth)
    points = [p for _,rows,_ in parts for p in rows]
    if finite_support is not None:
        end = len(case[0]["cells"])-(len(back_sites) if voxel_backing is not None else 0)
        support_cells = slice(end-len(base),end)
        support_rows = slice(len(parts)+end-len(base),len(parts)+end)
    for laws in line_laws:
        if len(laws)!=len(weights) or any(set(law)-{"heat_fraction","dn_dK","dn_z_dK"}
                or not 0<=law.get("heat_fraction",1)<=1 for law in laws):
            raise ValueError("supply optical slopes and heat fractions per layer then cube")
    case = _materials(case,line_laws,reference_K,valid_K)
    if local_columns:
        from . import focus_columns
        columns = focus_columns.mesh(parts,grid)
    state = np.full(weights.shape[1],reference_K,float)
    scale = np.ones(len(case))
    options = {}
    if interval is not None:
        previous,seconds,scale = interval
        state = previous.copy()
        options = dict(initial_K=previous.tolist(),times_s=[0,seconds])
    history = []
    for step in range(max_steps):
        rise = weights@(state-reference_K)
        projection = None
        if local_columns:
            shift,projection = focus_columns.bend(np,columns,grid,state,reference_K,mechanics)
        elif mechanics is not None:
            from .focus_solid import cubes
            if not case[0].get("cells"):
                raise ValueError("mechanics needs front cubes")
            projection = cubes(case[0],grid,state,reference_K,source=source,**mechanics)
        hot,results,lines,differences = [],[],[],[]
        for c,laws,gain in zip(case,line_laws,scale):
            if local_columns:
                current,result,heat = focus_columns.line(np,c,laws,state,reference_K,columns,shift,grid)
                hot.append(current)
                results.append(result)
                lines.append((heat*gain).tolist())
                continue
            current = deform(c,laws,rise.tolist())
            if projection:
                for cell,site in zip(current["cells"],projection["displacement_field"]["sites"]):
                    cell["center_nm"] = [x+d for x,d in zip(cell["center_nm"],site["delta_nm"])]
            current["near_nm"] = points+list(c.get("near_nm",()))
            if voxel_backing is not None:
                current = shift_origin(current,depth)
            result = solve(**current)
            hot.append(current)
            results.append(result)
            density = np.array([r["density_W_m3"] for r in result["rows"]])
            heat = np.zeros_like(state)
            gap = []
            start = 0
            for j,(ids,_,volume) in enumerate(parts):
                watts = volume*density[start:start+len(ids)]
                heat[ids] += watts*laws[j].get("heat_fraction",1)
                gap.append(float(result["absorbed_W"][j]-watts.sum()))
                start += len(ids)
            for j,power in enumerate(result.get("cell_absorbed_W",[]),len(parts)):
                heat += weights[j]*power*laws[j].get("heat_fraction",1)
            lines.append((heat*gain).tolist())
            differences.append(gap)
        total = np.sum(lines,axis=0)
        record = dict(temperature_K=state.tolist(),material_rise_K=rise.tolist(),
                      line_heat_W=lines,layer_minus_window_W=differences,
                      heat_W=float(total.sum()),receiver_W=[
                          [float(g*r["total_W"]) for r in o.get("receivers",[])] for o,g in zip(results,scale)])
        history.append(record)
        out = dict(source=source,history=history,case=hot,optical=results)
        if membrane is not None:
            out["membrane_sites"] = sites
            groups = [s["layer"] for s in sites]
            record["membrane_absorbed_W"] = [
                (gain*np.bincount(groups,weights=o["cell_absorbed_W"][:len(sites)],
                                  minlength=len(membrane["counts"]))).tolist()
                for gain,o in zip(scale,results)]
        if voxel_backing is not None:
            out.update(backing_sites=back_sites,optical_origin_z_nm=-depth)
            record["backing_temperature_K"] = (reference_K+rise[-len(back_sites):]).tolist()
            record["backing_absorbed_W"] = [
                (gain*np.asarray(o["cell_absorbed_W"][-len(back_sites):])).tolist()
                for gain,o in zip(scale,results)]
        if finite_support is not None:
            out["support_sites"] = base
            record["support_temperature_K"] = (reference_K+rise[support_rows]).tolist()
            record["support_absorbed_W"] = [
                (gain*np.asarray(o["cell_absorbed_W"][support_cells])).tolist()
                for gain,o in zip(scale,results)]
        if local_columns:
            del record["layer_minus_window_W"]
            record["interface_dz_nm"] = shift.tolist()
        if projection:
            out["mechanics"] = projection
            if not local_columns:
                record["centers_nm"] = [[x,y,z-depth] for c in hot[0]["cells"] for x,y,z in [c["center_nm"]]]
        if any(o["status"]!="computed" for o in results):
            return dict(out,status="quadrature_unresolved")
        generation = total/prod(grid["spacing_m"])
        thermal = physics(dict(kind="thermal",grid=dict(grid,generation_W_m3=generation.tolist()),**options))
        out.update(thermal=thermal)
        target = np.asarray(thermal["temperature_K"])
        delta = target-state
        residual = float(max(abs(delta)))
        imbalance = float(total.sum()-sum(thermal["environment_W"]))
        if interval is not None:
            energy, = thermal["intervals"]
            imbalance = float(total.sum()-(energy["environment_J"]+energy["sink_J"]+energy["stored_J"])/seconds)
        record.update(residual_K=residual,imbalance_W=imbalance)
        if not isfinite(imbalance) or abs(imbalance)>power_tolerance_W:
            return dict(out,status="thermal_balance_unresolved")
        if not np.all((target>=valid_K[0])&(target<=valid_K[1])):
            return dict(out,status="temperature_out_of_range")
        if residual<=tolerance_K:
            return dict(out,status="computed")
        state += relaxation*delta
    return dict(out,status="thermal_unresolved")


def steady(**request):
    return _step(**request,interval=None)


def transient(*,times_s,power_scale,initial_K=None,readouts=None,**request):
    """Re-solve optical loss and constrained motion at each backward Euler endpoint."""
    try:
        import numpy as np
        import os_physics
    except ImportError as exc:
        return dict(status="missing_dependency",requires=[exc.name])
    grid = request["grid"]
    count = prod(grid["shape"])
    state = np.asarray(initial_K if initial_K is not None else [request["reference_K"]]*count,float)
    t = np.asarray(times_s,float)
    gains = np.asarray(power_scale,float)
    low,high = request["valid_K"]
    if (("capacity_J_m3K" not in grid and "materials" not in grid) or t.ndim!=1 or len(t)<2 or t[0]!=0
            or not np.all(np.diff(t)>0) or not np.isfinite(t).all()
            or gains.shape!=(len(t)-1,len(request["case"])) or not np.isfinite(gains).all()
            or gains.min()<0 or state.shape!=(count,) or not np.all((state>=low)&(state<=high))):
        raise ValueError("require grid capacity, clock from zero, line powers and valid initial K")
    intervals = []
    out = dict(status="computed",source=request["source"],initial_K=state.tolist(),intervals=intervals)
    for i,(dt,scale) in enumerate(zip(np.diff(t),gains)):
        step = _step(**request,interval=(state,float(dt),scale))
        if step["status"]!="computed":
            return dict(out,status=step["status"],failed_interval=i,attempt=step)
        state = np.asarray(step["thermal"]["temperature_K"])
        last = step["history"][-1]
        # Preserve phase for later detector gates. Gains are power ratios.
        last["receiver_sqrt_W"] = [
            [[float(g**.5*x) for x in r["total_sqrt_W"]] for r in o.get("receivers",[])]
            for g,o in zip(scale,step["optical"])]
        intervals.append(dict(end_s=float(t[i+1]),power_scale=scale.tolist(),
                              iterations=len(step["history"]),endpoint=last,
                              temperature_K=state.tolist(),energy=step["thermal"]["intervals"][0],
                              receiver_J=[[float(p*dt) for p in line] for line in last["receiver_W"]]))
    for key in ("membrane_sites","support_sites","backing_sites","optical_origin_z_nm"):
        if key in step:
            out[key] = step[key]
    if readouts is not None:
        out["readouts"] = [detect(out,**r) for r in readouts]
    return out


def detect(result,*,source,line,receiver,local_sqrt_W,detuning_Hz,gates_s,electronics=None):
    """Integrate a phase-locked reference and one outgoing mode at an ideal splitter."""
    from cmath import exp
    from math import pi,sin,fsum
    if (result["status"]!="computed" or not isinstance(source,str) or not source.strip()
            or type(line)!=int or line<0 or type(receiver)!=int or receiver<0
            or not isfinite(detuning_Hz) or len(local_sqrt_W)!=2
            or not all(map(isfinite,local_sqrt_W)) or not gates_s):
        raise ValueError("require successful exposure, mode selection and sourced oscillator")
    local = complex(*local_sqrt_W)
    pieces = []
    t = 0.
    for row in result["intervals"]:
        fields = row["endpoint"].get("receiver_sqrt_W")
        stop = row["end_s"]
        if (not fields or line>=len(fields) or receiver>=len(fields[line])
                or not t<stop<float("inf")):
            raise ValueError("missing coherent mode trace or invalid interval")
        signal = complex(*fields[line][receiver])
        if not isfinite(abs(signal)):
            raise ValueError("invalid field")
        pieces.append((t,stop,signal))
        t = stop
    gates = []
    for start,end in gates_s:
        if not 0<=start<end<=t:
            raise ValueError("gate must lie within exposure")
        energies,beats = [],[]
        for left,right,signal in pieces:
            a,b = max(left,start),min(right,end)
            if a>=b:
                continue
            dt = b-a
            x = pi*detuning_Hz*dt
            phase = exp(-1j*pi*detuning_Hz*(a+b))
            energies.append(abs(signal)**2*dt)
            beats.append(signal.conjugate()*local*phase*(sin(x)/x if x else 1.)*dt)
        direct = fsum(energies)
        ref = abs(local)**2*(end-start)
        beat = sum(beats)
        gates.append(dict(start_s=start,end_s=end,signal_J=direct,local_J=ref,
                          plus_J=(direct+ref)/2+beat.real,minus_J=(direct+ref)/2-beat.real,
                          difference_J=2*beat.real,quadrature_J=2*beat.imag))
    out = dict(source=source,line=line,receiver=receiver,local_sqrt_W=local_sqrt_W,
               detuning_Hz=detuning_Hz,gates=gates)
    if electronics is not None:
        model = _dual if "arms" in electronics else _filter
        joint = model(pieces,gates,local,detuning_Hz,**electronics)
        if joint is not None:
            out["joint_noise"] = joint
        out["electronics"] = electronics
    return out


def _filter(pieces,gates,local,detuning_Hz,*,bandwidth_Hz,responsivity_A_W,
            initial_IQ_A=(0.,0.),mixer=None,dark_difference_A=0.):
    """Common single-pole response of two alternative balanced photocurrents."""
    pair = (responsivity_A_W if isinstance(responsivity_A_W,(list,tuple))
            else (responsivity_A_W,responsivity_A_W))
    if (not 0<bandwidth_Hz<float("inf") or not isfinite(dark_difference_A)
            or len(pair)!=2 or not all(0<r<float("inf") for r in pair)
            or len(initial_IQ_A)!=2 or not all(map(isfinite,initial_IQ_A))):
        raise ValueError("require positive bandwidth and responsivity and finite I/Q state")
    _response(pieces,gates,local,detuning_Hz,bandwidth_Hz,pair[0]-pair[1],sum(pair),
              initial_IQ_A,mixer,dark_difference_A)


def _dual(pieces,gates,local,detuning_Hz,*,arms,mixer=None,cross_gate_noise=False,
          shared_rin_Hz_inv=None,shared_rin_spectrum=None):
    """Retain each physical diode state before differencing the filtered currents."""
    from .focus_noise import covariance,combine,add_rin
    if shared_rin_Hz_inv is not None and (
            type(shared_rin_Hz_inv) not in (int,float) or not 0<=shared_rin_Hz_inv<float("inf")
            or any("noise" not in s for s in arms)):
        raise ValueError("shared RIN needs a nonnegative one-sided PSD and both arm noise settings")

    if shared_rin_spectrum is not None and (
            shared_rin_Hz_inv is not None or any("noise" not in s for s in arms)):
        raise ValueError("use one shared RIN model and both arm noise settings")

    def difference(rows,plus,minus):
        total = combine(plus,minus)
        if shared_rin_spectrum is not None:
            from .focus_noise import spectral_rin
            return spectral_rin(total,pieces,rows,local,detuning_Hz,arms,mixer,**shared_rin_spectrum)
        if shared_rin_Hz_inv is None:
            return total
        return add_rin(total,pieces,rows,local,detuning_Hz,arms,mixer,shared_rin_Hz_inv)

    if type(cross_gate_noise)!=bool or (cross_gate_noise and any("noise" not in s for s in arms)):
        raise ValueError("cross_gate_noise requires explicit noise on both arms")
    joint = []
    if len(arms)!=2:
        raise ValueError("supply plus and minus diode settings")
    outputs = []
    for sign,spec in zip((1,-1),arms):
        if set(spec)-{"bandwidth_Hz","responsivity_A_W","initial_IQ_A","dark_A","noise"}:
            raise ValueError("unknown diode setting")
        bandwidth = spec["bandwidth_Hz"]
        gain = spec["responsivity_A_W"]
        initial = spec.get("initial_IQ_A",[0.,0.])
        dark = spec.get("dark_A",0.)
        if (not 0<bandwidth<float("inf") or not 0<gain<float("inf")
                or not 0<=dark<float("inf") or len(initial)!=2 or not all(map(isfinite,initial))):
            raise ValueError("invalid bandwidth, responsivity, dark current or I/Q state")
        rows = [dict(start_s=g["start_s"],end_s=g["end_s"]) for g in gates]
        _response(pieces,rows,local,detuning_Hz,bandwidth,gain,sign*gain,initial,mixer,dark)
        if "noise" in spec:
            if cross_gate_noise:
                joint.append(covariance(pieces,rows,local,detuning_Hz,spec,sign,mixer,**spec["noise"]))
            for row in rows:
                row["noise"] = covariance(pieces,[row],local,detuning_Hz,spec,sign,mixer,**spec["noise"])
        outputs.append(rows)
    for gate,plus,minus in zip(gates,*outputs):
        gate["arms"] = [plus,minus]
        for key in plus:
            if key not in ("start_s","end_s","noise"):
                gate[key] = [a-b for a,b in zip(plus[key],minus[key])]

        if "noise" in plus or "noise" in minus:
            if "noise" not in plus or "noise" not in minus:
                raise ValueError("supply noise for both arms")
            gate["noise"] = difference([gate],plus["noise"],minus["noise"])
    if joint:
        return difference(gates,*joint)


def _response(pieces,gates,local,detuning_Hz,bandwidth_Hz,common_gain,beat_gain,
              initial_IQ_A,mixer,dark_difference_A):
    from cmath import exp
    from math import expm1, pi, sin, fsum
    rate = 2*pi*bandwidth_Hz
    freq = -2j*pi*detuning_Hz
    transfer = rate/(rate+freq)

    def advance(state,drive,dc,dt):
        # Particular solution plus homogeneous transient, with the drive at local t=0.
        x = rate*dt
        z = freq*dt
        decay_delta = expm1(-x)
        carrier_delta = complex(-2*sin(z.imag/2)**2,sin(z.imag))
        forced = drive*transfer
        new = state*exp(-x)-dc*decay_delta+forced*(carrier_delta-decay_delta)
        mean = -decay_delta/x if x else 1.
        carrier_mean = carrier_delta/z if z else 1.
        charge = dt*(state*mean+dc*(1-mean)+forced*(carrier_mean-mean))
        return new,charge

    if mixer is not None:
        if (set(mixer)!={"reference_Hz","phase_rad"} or not all(map(isfinite,mixer.values()))):
            raise ValueError("supply finite mixer reference_Hz and phase_rad")
        reference = 2j*pi*mixer["reference_Hz"]
        phase = 1j*mixer["phase_rad"]

    def mean_exp(z):
        if not z:
            return 1.
        # (exp(z)-1)/z with stable zero-frequency and short-gate limits.
        return (expm1(z.real)+exp(z.real)*complex(-2*sin(z.imag/2)**2,sin(z.imag)))/z

    def mix(state,drive,dc,start,dt):
        # Multiply twice the real filtered current by the complex RF reference.
        tone = drive*transfer
        transient = 2*(state-tone-dc).real
        return dt*exp(reference*start+phase)*(
            2*dc.real*mean_exp(reference*dt)
            +transient*mean_exp((reference-rate)*dt)
            +tone*mean_exp((reference+freq)*dt)
            +tone.conjugate()*mean_exp((reference-freq)*dt))

    states = []
    current = complex(*initial_IQ_A)
    for left,right,signal in pieces:
        # Both alternative optical phases have equal common-mode power.
        common = (abs(signal)**2+abs(local)**2)/2
        dc = (common_gain*common+dark_difference_A)*(1+1j)
        drive = beat_gain*signal.conjugate()*local*exp(freq*left)
        states.append((left,right,current,drive,dc))
        current,_ = advance(current,drive,dc,right-left)
    for gate in gates:
        charges,mixed = [],[]
        for left,right,current,drive,dc in states:
            a,b = max(gate["start_s"],left),min(gate["end_s"],right)
            if a>=b:
                continue
            at,_ = advance(current,drive,dc,a-left)
            local_drive = drive*exp(freq*(a-left))
            last,q = advance(at,local_drive,dc,b-a)
            charges.append(q)
            if mixer is not None:
                mixed.append(mix(at,local_drive,dc,a,b-a))
        if mixer is not None:
            width = gate["end_s"]-gate["start_s"]
            gate["demodulated_XY_A"] = [fsum(q.real for q in mixed)/width,
                                        fsum(q.imag for q in mixed)/width]
        gate.update(end_IQ_A=[last.real,last.imag],
                    integrated_IQ_C=[fsum(q.real for q in charges),fsum(q.imag for q in charges)])


def assess(result,*,readout,limits,source,time_sqrt_W,model_sqrt_W):
    """Push attributed uniform complex trace radii through causal filters and gates."""
    from math import expm1,pi,fsum
    if not isinstance(source,str) or not source.strip() or not limits:
        raise ValueError("supply error provenance and gate limits")
    if result["status"]!="computed":
        return dict(status="unresolved",reason=result["status"])
    record = detect(result,**readout)
    e = readout.get("electronics")
    if not e:
        raise ValueError("current limits require receiver electronics")
    if "arms" in e:
        arms = [(a["bandwidth_Hz"],a["responsivity_A_W"],a["responsivity_A_W"])
                for a in e["arms"]]
    else:
        r = e["responsivity_A_W"]
        a,b = r if isinstance(r,(tuple,list)) else (r,r)
        arms = [(e["bandwidth_Hz"],abs(a-b),a+b)]
    local = abs(complex(*readout["local_sqrt_W"]))
    intervals = result["intervals"]
    if any(len(v)!=len(intervals) or any(type(d) not in (float,int) or not 0<=d<float("inf")
           for d in v) for v in (time_sqrt_W,model_sqrt_W)):
        raise ValueError("supply a nonnegative field radius per interval for each source")
    checks = []
    for test in limits:
        i,key,j = test["gate"],test["channel"],test["component"]
        lo,hi = test["range"]
        if (type(i)!=int or not 0<=i<len(record["gates"]) or type(j)!=int or j not in (0,1)
                or key not in ("end_IQ_A","integrated_IQ_C","demodulated_XY_A")
                or key not in record["gates"][i] or not -float("inf")<lo<=hi<float("inf")):
            raise ValueError("give existing channel, component 0 or 1, gate index and ordered limits")
        gate = record["gates"][i]
        start,end = gate["start_s"],gate["end_s"]
        center = gate[key][j]

        def propagate(arm,errors,previous):
            bandwidth,common,beat = arm
            rate = 2*pi*bandwidth
            left = state = 0.
            charge = []
            for row,radius,prior in zip(intervals,errors,previous):
                field = row["endpoint"]["receiver_sqrt_W"][readout["line"]][readout["receiver"]]
                # Allocate the mixed quadratic term to the model contribution.
                drive = radius*(common*(abs(complex(*field))+prior+radius/2)+beat*local)
                right = min(end,row["end_s"])
                a = min(right,max(start,left))
                state += (drive-state)*(-expm1(-rate*(a-left)))
                if right>a:
                    # Positive exponential kernel. The envelope moves monotonically
                    # over this segment, so endpoint maximum bounds the integral.
                    final = state+(drive-state)*(-expm1(-rate*(right-a)))
                    charge.append((right-a)*max(state,final))
                    state = final
                left = right
                if right==end:
                    break
            if key=="end_IQ_A":
                return state
            return fsum(charge)*(2/(end-start) if key=="demodulated_XY_A" else 1.)

        time = fsum(propagate(arm,time_sqrt_W,[0.]*len(intervals)) for arm in arms)
        model = fsum(propagate(arm,model_sqrt_W,time_sqrt_W) for arm in arms)
        low,high = center-(time+model),center+(time+model)
        status = ("pass" if lo<=low and high<=hi else
                  "fail" if high<lo or low>hi else "unresolved")
        checks.append(dict(test=test,nominal=center,time_error=time,model_error=model,
                           bounds=[low,high],status=status))
    return dict(status=next((s for s in ("fail","unresolved") if any(c["status"]==s for c in checks)),
                            "pass"),checks=checks,source=source,readout=record,
                time_sqrt_W=time_sqrt_W,model_sqrt_W=model_sqrt_W)


def assess_joint(result, *, readout, limits, source, model_sqrt_W, sigma,
                 time_sqrt_W=None, comparison=None):
    """Conditional noise margins for linear combinations of equal-unit gate readings."""
    from math import fsum, sqrt, isfinite
    if not limits or type(sigma) not in (float,int) or not 0<sigma<float("inf"):
        raise ValueError("supply joint limits and a positive noise multiplier")
    if (time_sqrt_W is None)==(comparison is None):
        raise ValueError("give time radii or an independent time grid")
    if result["status"]!="computed":
        return dict(status="unresolved",reason=result["status"])
    if comparison is not None:
        if comparison["status"]!="computed":
            return dict(status="unresolved",reason=comparison["status"])
        # The two traces are right-endpoint holds. Compare at every overlap
        # rather than interpolating across discontinuities.
        line,receiver = readout["line"],readout["receiver"]
        def field(row):
            z = complex(*row["endpoint"]["receiver_sqrt_W"][line][receiver])
            if not isfinite(abs(z)):
                raise ValueError("invalid comparison field")
            return z
        rows = comparison["intervals"]
        if (not rows or rows[-1]["end_s"]!=result["intervals"][-1]["end_s"]
                or any(not a<b["end_s"] for a,b in zip([0]+[r["end_s"] for r in rows],rows))):
            raise ValueError("require matching total time and increasing endpoints")
        time_sqrt_W = []
        i = 0
        for row in result["intervals"]:
            z = field(row)
            errors = []
            while True:
                errors.append(abs(z-field(rows[i])))
                if rows[i]["end_s"]>=row["end_s"]:
                    i += int(rows[i]["end_s"]==row["end_s"])
                    break
                i += 1
            time_sqrt_W.append(max(errors))
    labels = {("end_IQ_A",0):"end_I_A",("integrated_IQ_C",0):"integrated_I_C",
              ("demodulated_XY_A",0):"X_A",("demodulated_XY_A",1):"Y_A"}
    tests = []
    for limit in limits:
        terms = limit["terms"]
        lo,hi = limit["range"]
        if (not terms or not -float("inf")<lo<=hi<float("inf")
                or len({t["channel"][-1] for t in terms})!=1):
            raise ValueError("give ordered limits and same-unit terms")
        for t in terms:
            w = t["weight"]
            if ((t["channel"],t["component"]) not in labels or type(w) not in (float,int)
                    or not isfinite(w) or not w):
                raise ValueError("require nonzero weights on physical noise channels")
            tests.append(dict(t,range=[lo,hi]))
    base = assess(result,readout=readout,limits=tests,source=source,
                  time_sqrt_W=time_sqrt_W,model_sqrt_W=model_sqrt_W)
    joint = base["readout"].get("joint_noise")
    if joint is None:
        raise ValueError("enable cross_gate_noise on both arms")
    out = dict(source=source,sigma=sigma,readout=base["readout"],model_sqrt_W=model_sqrt_W,
               time_sqrt_W=time_sqrt_W,time_method="grid_difference" if comparison is not None else "supplied",
               checks=[])
    if joint["status"]!="computed" or ("rin_band_Hz" in joint and "covariance_max" not in joint):
        return dict(out,status="unresolved",reason="incomplete_noise_budget")
    low = joint.get("covariance_min",joint["covariance"])
    high = joint.get("covariance_max",joint["covariance"])
    checks = iter(base["checks"])
    for limit in limits:
        parts = []
        for t in limit["terms"]:
            label = labels[t["channel"],t["component"]]
            index = len(joint["labels"])*t["gate"]+joint["labels"].index(label)
            parts.append((index,t["weight"],next(checks)))
        variance = fsum(x*y*(high if x*y>=0 else low)[i][j]
                        for i,x,_ in parts for j,y,_ in parts)
        if not 0<=variance<float("inf"):
            return dict(out,status="unresolved",reason="invalid_variance")
        center = fsum(w*c["nominal"] for _,w,c in parts)
        time,model = [fsum(abs(w)*c[k] for _,w,c in parts) for k in ("time_error","model_error")]
        noise = sigma*sqrt(variance)
        radius = time+model+noise
        lo,hi = limit["range"]
        status = ("pass" if lo<=center-radius and center+radius<=hi else
                  "fail" if center+radius<lo or center-radius>hi else "unresolved")
        out["checks"].append(dict(test=limit,nominal=center,time_error=time,model_error=model,
                                  noise_margin=noise,bounds=[center-radius,center+radius],status=status))
    return dict(out,status=next((s for s in ("fail","unresolved")
                if any(c["status"]==s for c in out["checks"])),"pass"))
