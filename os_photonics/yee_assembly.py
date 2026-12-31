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


def transient(*,bins,first,shape,grid,repetition_Hz,times_s,power_scale,initial_K,mechanics=None):
    """Freeze optical states at interval starts and advance Physics by backward Euler."""
    import numpy as np
    from os_physics import solve
    matrices,counts,overlaps = _register(bins,first,shape,grid,mechanics)
    times = np.asarray(times_s,float)
    scale = np.asarray(power_scale,float)
    field = np.asarray(initial_K,float)
    size = math.prod(grid["shape"])
    if field.ndim==0:
        field = np.full(size,field)
    if (times.ndim!=1 or len(times)<2 or times[0]!=0 or not np.isfinite(times).all()
            or (np.diff(times)<=0).any() or scale.shape!=(len(times)-1,len(bins))
            or not np.isfinite(scale).all() or (scale<0).any() or not 0<repetition_Hz<math.inf
            or field.shape!=(size,) or not np.isfinite(field).all() or (field<=0).any()):
        raise ValueError("supply increasing times from zero, nonnegative interval powers and positive K")
    x,y,z = matrices
    result = dict(intervals=[],repetition_Hz=repetition_Hz,cell_coverage=[f.sum() for i,f in overlaps],
                  minimum_axis_coverage=[m.sum(axis=0).min() for m in matrices])
    if any(abs(v-1)>1e-10 for v in result["cell_coverage"]+result["minimum_axis_coverage"]):
        return dict(result,status="incomplete_coverage")
    for step,t in enumerate(times):
        cube = field.reshape(grid["shape"][::-1])
        profile = z.T@(y.sum(axis=1)@cube@x.sum(axis=1))/math.prod(shape)
        means = [float(v.mean()) for v in np.split(profile,np.cumsum(counts)[:-1])]
        local = [float(field[ids]@frac) for ids,frac in overlaps]
        state = dict(time_s=t,mean_K=means,cell_K=local,temperature_K=field.tolist())
        result["endpoint"] = state
        for i,b in enumerate(bins):
            for law,temp in zip(b["laws"]+b["cell_laws"],means+local):
                lo,hi = law["valid_K"]
                if not 0<lo<=temp<=hi<math.inf:
                    return dict(result,status="outside_temperature_range",failed_bin=i)
        strain = np.zeros((len(local),3,3))
        if mechanics is not None:
            state["mechanics"],strain = _strain(bins[0]["case"],grid,field,mechanics)
        if step==len(scale):
            break
        rows = []
        total = np.zeros(size)
        for i,(b,factor) in enumerate(zip(bins,scale[step])):
            if factor==0:
                rows.append(dict(status="dark",power_scale=0))
                continue
            case = b["case"]
            hot = [_hot(c,l,k,e) for c,l,k,e in zip(case["cells"],b["cell_laws"],local,strain)]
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
        dt = times[step+1]-t
        thermal = solve(dict(kind="thermal",grid=mapping["grid"],initial_K=field.tolist(),
                             times_s=[0.,dt],path_energy=True))
        field = np.asarray(thermal["temperature_K"])
        result["intervals"].append(dict(start=state,end_s=t+dt,bins=rows,mapping=mapping,thermal=thermal))
    return dict(result,status="computed")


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


if __name__=="__main__":
    json.dump(example() if "--example" in sys.argv[1:] else transient(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
