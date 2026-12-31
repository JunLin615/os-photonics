"""Steady thermo-optic return for a finite patch with a transparent support."""
from math import prod, isfinite
from . import rcwa_patch_stack as patch
from .rcwa import _index, _real


def _map(parts, grid, offset):
    import numpy as np
    shape = grid["shape"]
    if (grid["frame"]!="bench" or "generation_W_m3" in grid or len(shape)!=3
            or any(type(n)!=int or n<1 for n in shape)
            or len(grid["spacing_m"])!=3 or len(grid["origin_m"])!=3 or len(offset)!=3
            or not all(isfinite(x) for x in [*grid["origin_m"],*offset])
            or any(not 0<h<float("inf") for h in grid["spacing_m"])):
        raise ValueError("use a registered bench grid and patch origin")
    axes = [(grid["origin_m"][i]-offset[i]+np.arange(n+1)*grid["spacing_m"][i])*1e9
            for i,n in enumerate(shape)]
    for p in parts:
        terms = []
        for a,b,edges in zip(p["low_nm"],p["high_nm"],axes):
            overlap = np.diff(np.clip((edges-a)/(b-a),0.,1.))
            terms.append((np.flatnonzero(overlap),overlap[overlap>0]))
        x,y,z = terms
        ids = x[0]+shape[0]*(y[0][:,None]+shape[1]*z[0][:,None,None])
        yield ids.ravel(),np.einsum("i,j,k->kji",x[1],y[1],z[1]).ravel()


def steady(*, case, grid, origin_m, laws, max_steps, tolerance_K, relaxation=1.):
    """Update a shared complex index per stripe type using volume-average K."""
    import numpy as np
    from os_physics import solve
    _real(tolerance_K)
    if (type(max_steps)!=int or max_steps<1 or _real(relaxation)>1
            or not laws):
        raise ValueError("supply material laws, positive budgets and relaxation in (0,1]")
    for medium in case["support"]:
        eps = medium["epsilon_r"]
        if isinstance(eps,list) and eps[1]!=0:
            raise ValueError("lossy support needs separate background heating")
    keys = {}
    for law in laws:
        key = law["layer"],law["segment"]
        lo,hi = law["valid_K"]
        if (any(type(i)!=int or i<0 for i in key) or key in keys
                or not 0<lo<=law["reference_K"]<=hi<float("inf")
                or not all(isfinite(law[k]) for k in ("dn_per_K","dk_per_K"))):
            raise ValueError("supply distinct layer and segment laws with a valid range")
        keys[key] = len(keys)
    temps = np.array([l["reference_K"] for l in laws],float)
    report = dict(history=[],origin_m=origin_m,laws=laws,tolerance_K=tolerance_K,
                  relaxation=relaxation,grid_refinement_verified=False)
    for step in range(max_steps):
        layers = [dict(l,segments=list(l["segments"])) for l in case["layers"]]
        for (i,j),k in keys.items():
            if i>=len(layers) or j>=len(layers[i]["segments"]):
                raise ValueError("unknown layer or segment")
            width,index = layers[i]["segments"][j]
            law = laws[k]
            hot = _index(index)+(float(temps[k])-law["reference_K"])*complex(law["dn_per_K"],law["dk_per_K"])
            layers[i]["segments"][j] = [width,[hot.real,hot.imag]]
        optical = patch.solve(**dict(case,layers=layers))
        report.update(optical=optical,used_K=temps.tolist())
        if optical["status"]!="within_tolerance":
            return dict(history=report["history"],optical=optical,used_K=temps.tolist(),status="unresolved_optical")
        parts = optical["parts"]
        if not step:
            overlaps = list(_map(parts,grid,origin_m))
            coverage = report["coverage"] = [float(f.sum()) for _,f in overlaps]
            if any(abs(v-1)>1e-10 for v in coverage):
                return dict(report,status="incomplete_coverage")
        watts = np.zeros(prod(grid["shape"]))
        for heat,(ids,f) in zip(optical["fine"]["heat_W"],overlaps):
            watts[ids] += heat*f
        heated = dict(grid,generation_W_m3=(watts/prod(grid["spacing_m"])).tolist())
        thermal = solve(dict(kind="thermal",grid=heated))
        field = np.asarray(thermal["temperature_K"])
        local = [float(field[ids]@f) for ids,f in overlaps]
        sums = np.zeros(len(keys))
        volumes = np.zeros(len(keys))
        for p,t in zip(parts,local):
            k = keys.get((p["layer"],p["segment"]))
            if k is not None:
                sums[k] += t*p["volume_nm3"]
                volumes[k] += p["volume_nm3"]
        target = sums/volumes
        residual = float(max(abs(target-temps)))
        report.update(grid=heated,thermal=thermal,part_K=local)
        report["history"].append(dict(used_K=temps.tolist(),proposal_K=target.tolist(),
            residual_K=residual,mapped_W=float(watts.sum()),patch_W=sum(optical["fine"]["heat_W"])))
        if any(not law["valid_K"][0]<=t<=law["valid_K"][1] for t,law in zip(target,laws)):
            return dict(report,status="outside_temperature_range")
        if residual<=tolerance_K:
            return dict(report,status="converged")
        temps += relaxation*(target-temps)
    return dict(report,status="unresolved")


def example():
    case = patch.example()
    case.update(irradiance_W_m2=1e9)
    grid = dict(frame="bench",origin_m=[-120e-9,-30e-9,0.],spacing_m=[40e-9,30e-9,25e-9],
                shape=[4,2,4],k_W_mK=1.,faces={"z+":dict(temperature_K=300.)})
    laws = [dict(layer=j,segment=0,reference_K=300.,valid_K=[295.,320.],dn_per_K=.001,
                 dk_per_K=.0001) for j in (0,1)]
    return dict(case=case,grid=grid,origin_m=[0.,0.,0.],laws=laws,max_steps=8,tolerance_K=1e-5)
