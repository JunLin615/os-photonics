"""Lagged thermal and constrained strain feedback on a common Yee assembly."""
import itertools
import json
import math
import sys

from . import yee_volume, yee_current


def _strain(case,grid,temperature,mechanics):
    """Volume mean of the symmetric gradient in each occupied cube."""
    import numpy as np
    from . import focus_solid
    pitch = case["pitch_nm"]
    cubes = dict(pitch_nm=pitch,cells=[dict(center_nm=(pitch*np.asarray(c["ijk"])).tolist())
                                      for c in case["cells"]])
    projection = focus_solid.cubes(cubes,grid,temperature,**mechanics)
    solid = projection["solid"]
    nodes = np.asarray(solid["nodes_m"])[solid["tetrahedra"]]
    motion = np.asarray(projection["result"]["displacement_m"])[solid["tetrahedra"]]
    grad = np.linalg.solve(nodes[:,1:]-nodes[:,:1],motion[:,1:]-motion[:,:1])
    strain = .5*(grad+grad.transpose(0,2,1))
    averages = np.array([sum(w*strain[i] for i,w in row["volume_fractions"])
                         for row in projection["trace"]])
    projection["cell_strain"] = averages.tolist()
    return projection,averages


def _hot(cell,law,temp,strain):
    import numpy as np
    ident = np.eye(3)
    er = yee_current._tensor(cell["epsilon_r"],1)
    sigma = yee_current._tensor(cell["sigma_S_m"],0)
    delta = temp-law["reference_K"]
    er += ident*(law.get("depsilon_per_K",0)*delta+
                 law.get("depsilon_per_dilation",0)*np.trace(strain))
    er += law.get("depsilon_per_strain",0)*strain
    sigma *= 1+law.get("relative_sigma_per_K",0)*delta
    return dict(cell,epsilon_r=er.tolist(),sigma_S_m=sigma.tolist())


def _register(bins,first,shape,grid,mechanics):
    import numpy as np
    if not bins or len({b["case"]["wavelength_nm"] for b in bins})!=len(bins):
        raise ValueError("supply distinct spectral bins")
    base = bins[0]["case"]
    sites = [c["ijk"] for c in base["cells"]]
    registration = yee_volume._registration(bins[0])
    if (not sites or len(first)!=2 or len(shape)!=2 or any(type(i)!=int for i in first)
            or any(type(n)!=int or not 1<=n<=24 for n in shape)
            or any(law.get("expansion_per_K",0) for law in bins[0]["laws"])):
        raise ValueError("supply occupied cells, fixed layers and a valid xy window")
    for b in bins:
        if (yee_volume._registration(b)!=registration or [c["ijk"] for c in b["case"]["cells"]]!=sites
                or len(b["cell_laws"])!=len(sites) or not 0<b["bandwidth_Hz"]<math.inf):
            raise ValueError("use common geometry, one law per cell and positive bin widths")
        yee_current._Material(b["case"]["cells"],b["case"]["shape"],backend="fft")
        for law in b["cell_laws"]:
            if set(law)-{"reference_K","valid_K","depsilon_per_K","relative_sigma_per_K",
                         "depsilon_per_dilation","depsilon_per_strain"} or not 0<law["reference_K"]<math.inf:
                raise ValueError("invalid cell law")
            if mechanics is None and (law.get("depsilon_per_dilation") or law.get("depsilon_per_strain")):
                raise ValueError("strain feedback requires mechanics")
    depth = base["depths_cells"][-1]
    counts = [l["cells"] for l in base["layers"][:-1]]+[int(depth)]
    if depth!=int(depth) or not 1<=sum(counts)<=24 or any(type(v)!=int or v<=0 for v in counts):
        raise ValueError("supply integer depths within 24 pitches")
    spacing = [base["pitch_nm"]*1e-9]*3
    origin = (np.r_[np.array(first)-.5,base["interface"]-.5]*spacing).tolist()
    matrices = yee_volume._matrices(grid,origin,spacing,[*shape,sum(counts)])
    overlaps = list(yee_volume._cell_overlaps(grid,spacing,sites))
    return matrices,counts,overlaps


def _transport(case,projection):
    """Translate each constant cube onto the fixed lattice by overlap."""
    import numpy as np
    transfer = {}
    for i,(cell,site) in enumerate(zip(case["cells"],projection["displacement_field"]["sites"])):
        shift = np.asarray(site["delta_nm"])/case["pitch_nm"]
        base = np.floor(shift)
        fraction = shift-base
        for corner in itertools.product((0,1),repeat=3):
            weight = float(np.prod(np.where(corner,fraction,1-fraction)))
            if weight:
                p = tuple(int(v) for v in (np.array(cell["ijk"])+base+corner))
                transfer.setdefault(p,[]).append([i,weight])
    return [dict(ijk=list(p),contributors=parts,occupancy=sum(w for _,w in parts))
            for p,parts in transfer.items()]


def _mix(cells,transport):
    """Superpose excess susceptibility without erasing overlapping weights."""
    import numpy as np
    result = []
    for site in transport:
        er = np.eye(3)
        sigma = np.zeros((3,3))
        poles = []
        for i,w in site["contributors"]:
            cell = cells[i]
            er += w*(np.asarray(cell["epsilon_r"])-np.eye(3))
            sigma += w*np.asarray(cell["sigma_S_m"])
            for pole in cell.get("lorentz",[]):
                poles.append(dict(pole,delta_epsilon=w*pole["delta_epsilon"]))
        result.append(dict(ijk=site["ijk"],epsilon_r=er.tolist(),sigma_S_m=sigma.tolist(),lorentz=poles))
    return result


def transient(*,bins,first,shape,grid,repetition_Hz,times_s,power_scale,initial_K,mechanics=None,
              transport=False):
    """Freeze optical states at interval starts and advance Physics by backward Euler."""
    import numpy as np
    times = np.asarray(times_s,float)
    scale = np.asarray(power_scale,float)
    if (times.ndim!=1 or len(times)<2 or times[0]!=0 or not np.isfinite(times).all()
            or (np.diff(times)<=0).any() or scale.shape!=(len(times)-1,len(bins))):
        raise ValueError("supply increasing times from zero and one scale per interval and bin")
    return _run(bins,first,shape,grid,repetition_Hz,scale,initial_K,mechanics,transport,times=times)


def steady(*,bins,first,shape,grid,repetition_Hz,power_scale,initial_K,max_steps,tolerance_K,
           relaxation=1.,mechanics=None,transport=False):
    """Seek a coupled fixed point with a full-grid unrelaxed residual."""
    import numpy as np
    scale = np.asarray(power_scale,float)
    if (type(max_steps)!=int or max_steps<1 or not 0<tolerance_K<math.inf
            or not 0<relaxation<=1 or scale.shape!=(len(bins),)):
        raise ValueError("supply positive steps, tolerance, relaxation <= 1 and one scale per bin")
    grid = {k:v for k,v in grid.items() if k!="capacity_J_m3K"}
    return _run(bins,first,shape,grid,repetition_Hz,scale,initial_K,mechanics,transport,
                max_steps=max_steps,tolerance_K=tolerance_K,relaxation=relaxation)


def _run(bins,first,shape,grid,repetition_Hz,scale,initial_K,mechanics,transport,
         times=None,max_steps=None,tolerance_K=None,relaxation=None):
    import numpy as np
    from os_physics import solve
    if type(transport)!=bool or (transport and mechanics is None):
        raise ValueError("transport requires a bench solid")
    matrices,counts,overlaps = _register(bins,first,shape,grid,mechanics)
    field = np.asarray(initial_K,float)
    size = math.prod(grid["shape"])
    if field.ndim==0:
        field = np.full(size,field)
    if (not np.isfinite(scale).all() or (scale<0).any() or not 0<repetition_Hz<math.inf
            or field.shape!=(size,) or not np.isfinite(field).all() or (field<=0).any()):
        raise ValueError("supply nonnegative powers, positive repetition rate and positive K")
    x,y,z = matrices
    result = dict(repetition_Hz=repetition_Hz,cell_coverage=[f.sum() for i,f in overlaps],
                  minimum_axis_coverage=[m.sum(axis=0).min() for m in matrices])
    if any(abs(v-1)>1e-10 for v in result["cell_coverage"]+result["minimum_axis_coverage"]):
        return dict(result,status="incomplete_coverage")
    if times is None:
        result.update(history=[],relaxation=relaxation,tolerance_K=tolerance_K)
    else:
        result.update(intervals=[])
    checking = False
    for step in range(max_steps+1 if times is None else len(times)):
        cube = field.reshape(grid["shape"][::-1])
        profile = z.T@(y.sum(axis=1)@cube@x.sum(axis=1))/math.prod(shape)
        means = [float(v.mean()) for v in np.split(profile,np.cumsum(counts)[:-1])]
        local = [float(field[ids]@frac) for ids,frac in overlaps]
        state = dict(mean_K=means,cell_K=local,temperature_K=field.tolist())
        if times is not None:
            state["time_s"] = times[step]
        result["proposal" if checking else "endpoint"] = state
        strain = np.zeros((len(local),3,3))
        base = bins[0]["case"]
        if mechanics is not None:
            state["mechanics"],strain = _strain(base,grid,field,mechanics)
        if transport:
            transfer = state["transport"] = _transport(base,state["mechanics"])
            sites = [r["ijk"] for r in transfer]
            if any(p[2]>=base["interface"]-1 or any(not 0<=x<n for x,n in zip(p,b["case"]["shape"]))
                   for p in sites for b in bins):
                return dict(result,status="outside_optical_domain")
            local = state["cell_K"] = [0.]*len(local)
            moved = yee_volume._cell_overlaps(grid,[base["pitch_nm"]*1e-9]*3,sites)
            for row,(ids,frac) in zip(transfer,moved):
                row["coverage"] = frac.sum()
                if abs(frac.sum()-1)>1e-10:
                    return dict(result,status="incomplete_coverage")
                for index,w in row["contributors"]:
                    local[index] += w*float(field[ids]@frac)
        for i,b in enumerate(bins):
            for law,temp in zip(b["laws"]+b["cell_laws"],means+local):
                lo,hi = law["valid_K"]
                if not 0<lo<=temp<=hi<math.inf:
                    return dict(result,status="outside_temperature_range",failed_bin=i)
        if checking:
            return dict(result,status="converged")
        if times is not None and step==len(scale):
            break
        rows = []
        total = np.zeros(size)
        for i,(b,factor) in enumerate(zip(bins,scale if times is None else scale[step])):
            if factor==0:
                rows.append(dict(status="dark",power_scale=0))
                continue
            case = b["case"]
            hot = [_hot(c,l,k,e) for c,l,k,e in zip(case["cells"],b["cell_laws"],local,strain)]
            if transport:
                hot = _mix(hot,transfer)
            row = yee_volume._evaluate(dict(b,case=dict(case,cells=hot)),means,first,shape)
            if row["status"]!="computed":
                return dict(result,status=row["status"],failed_bin=i,failure=row)
            power = yee_volume.project(volume=row["volume"],grid=grid,bandwidth_Hz=b["bandwidth_Hz"],
                                       repetition_Hz=repetition_Hz*factor,include_cells=True)
            total += power.pop("grid")["generation_W_m3"]
            row.update(power=power,power_scale=factor,cells=hot)
            rows.append(row)
        mapping = {k:math.fsum(r["power"][k] for r in rows if "power" in r)
                   for k in ("source_W","mapped_W","mapped_voxel_W","unassigned_W","vacuum_W","balance_W")}
        mapping["grid"] = dict(grid,generation_W_m3=total.tolist())
        if times is None:
            thermal = solve(dict(kind="thermal",grid=mapping["grid"]))
            delta = np.asarray(thermal["temperature_K"])-field
            residual = float(abs(delta).max())
            result.update(thermal=thermal,mapping=mapping,bins=rows)
            result["history"].append(dict(mean_K=means,cell_K=local,residual_K=residual,
                                          mapped_W=mapping["mapped_W"]))
            checking = residual<=tolerance_K
            if not checking and step+1==max_steps:
                return dict(result,status="unresolved")
            field = np.asarray(thermal["temperature_K"]) if checking else field+relaxation*delta
            continue
        t = times[step]
        dt = times[step+1]-t
        thermal = solve(dict(kind="thermal",grid=mapping["grid"],initial_K=field.tolist(),
                             times_s=[0.,dt],path_energy=True))
        field = np.asarray(thermal["temperature_K"])
        result["intervals"].append(dict(start=state,end_s=times[step+1],bins=rows,mapping=mapping,thermal=thermal))
    return dict(result,status="computed")


def refine(**job):
    """Compare endpoint fields and integrated budgets after halving each step."""
    import numpy as np
    coarse = transient(**job)
    if coarse["status"]!="computed":
        return dict(status=coarse["status"],coarse=coarse)
    times = [0.]
    factors = []
    for t,f in zip(job["times_s"][1:],job["power_scale"]):
        times.extend([times[-1]+(t-times[-1])/2,t])
        factors.extend([f,f])
    fine = transient(**dict(job,times_s=times,power_scale=factors))
    result = dict(status=fine["status"],coarse=coarse,fine=fine)
    if fine["status"]!="computed":
        return result

    def budgets(rows):
        energy = {}
        for r in rows:
            dt = r["end_s"]-r["start"]["time_s"]
            for k,v in r["mapping"].items():
                if k.endswith("_W"):
                    name = k[:-2]+"_J"
                    energy[name] = energy.get(name,0.)+v*dt
            for k,v in r["thermal"]["intervals"][0].items():
                if k.endswith("_J") and isinstance(v,(int,float)):
                    energy[k] = energy.get(k,0.)+v
        return energy

    comparison = []
    for i,row in enumerate(coarse["intervals"]):
        pair = fine["intervals"][2*i:2*i+2]
        a,b = budgets([row]),budgets(pair)
        delta = np.subtract(pair[1]["thermal"]["temperature_K"],row["thermal"]["temperature_K"])
        comparison.append(dict(time_s=row["end_s"],max_abs_K=abs(delta).max(),
                               fine_minus_coarse={k:b[k]-v for k,v in a.items()}))
    return dict(result,comparison=comparison)


def example():
    """Synthetic heated pair on a constrained linear tetrahedral block."""
    job = yee_volume.band_example()
    for k in ("max_steps","tolerance_K"):
        del job[k]
    for b in job["bins"]:
        b["laws"] = [dict(l,expansion_per_K=0) for l in b["laws"]]
        b["cell_laws"] = [dict(reference_K=300,valid_K=[290,360],depsilon_per_K=.01,
                               relative_sigma_per_K=.02,depsilon_per_strain=80) for _ in range(2)]
    job["grid"].update(origin_m=[-81e-9,-83e-9,100e-9],shape=[5,5,7],
                       k_W_mK=[.6]*50+[1.5]*125,capacity_J_m3K=[1e6]*75+[2e6]*100)
    xyz = [[x*1e-9,y*1e-9,z*1e-9] for z in (125,175) for y in (25,75) for x in (25,75,125)]
    tet = [[i,i+a,i+a+b,i+10] for i in (0,1) for a,b,c in itertools.permutations([1,3,6])]
    solid = dict(kind="solid",frame="bench",nodes_m=xyz,tetrahedra=tet,
                 materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(tet),
                 fixed=[3*i+j for i in range(12) for j in range(3) if i<6 or j!=2])
    mechanics = dict(solid=solid,tolerance_m=1e-18,reference_K=300,source="synthetic constrained pair")
    return dict(job,times_s=[0,1e-7,2e-7,4e-7],power_scale=[[1,1],[.8,1],[0,0]],
                initial_K=300,mechanics=mechanics)


def steady_example():
    job = example()
    del job["times_s"]
    return dict(job,transport=True,power_scale=[1,1],max_steps=8,tolerance_K=1e-6)


if __name__=="__main__":
    demo,action = ((steady_example,steady) if "--steady" in sys.argv[1:]
                   else (example,refine if "--refine" in sys.argv[1:] else transient))
    json.dump(demo() if "--example" in sys.argv[1:] else action(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
