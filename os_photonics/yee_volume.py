"""Local absorption in planar Yee media and feedback from a bench thermal grid."""
import json
import math
import sys

from . import yee_current, yee_layers, yee_stack, yee_modes
from .yee3d import MU, C


def _intensity(state, summary, weights, first, shape, counts):
    """Edge work on each unit interval, z, y, x order."""
    import numpy as np
    t, n = state["t"], summary["nodes"]
    a = np.pi*(np.arange(2*n)+.5)/n-np.pi
    u = a-.42j*np.sin(a)
    w = (1-.42j*np.cos(a))/(2*n)
    x,y = (v.ravel() for v in np.meshgrid(u,u))
    px,py = 2*np.sin(x/2),2*np.sin(y/2)
    rho2 = px**2+py**2
    fields = []
    p,q,*_ = yee_layers.waves(t,rho2,summary["layers"],fields=fields)
    k = np.column_stack((x,y,q))
    keys = [(tuple(pos),axis) for pos,axis in state["keys"]]
    col = yee_modes._complex(state["joint"])@weights
    kernel = np.outer(w,w).ravel()*1j*t*t/(2*np.sin(q))
    s,d = yee_stack._basis(px,py,p,t)
    te,tm = (kernel*(yee_stack._amplitude(k,b,keys,summary["interface"]-.5)@col)
             for b in (s,d))

    def matrices(start,size):
        return [np.exp(1j*np.outer(start+np.arange(size+j)-j/2,u)) for j in (0,1)]
    X,Y = (matrices(i,l) for i,l in zip(first,shape))

    def work(spec,i,j):
        power = abs(Y[j]@spec.reshape(2*n,2*n)@X[i].T)**2
        if i:
            power = (power[:,:-1]+power[:,1:])/2
        if j:
            power = (power[:-1]+power[1:])/2
        return power

    for row,(left,right),count in zip(summary["layers"],fields,counts):
        e = yee_layers.permittivity(row)
        r = np.sqrt(e*t*t-rho2)
        phase = 2j*np.arcsin(r/2)

        def tangential(z):
            f,g = left*np.exp(phase*z)+right*np.exp(phase*(count-z))
            return (work(s[:,0]*te*f+d[:,0]*tm*g,0,1)
                    +work(s[:,1]*te*f+d[:,1]*tm*g,1,0))

        prev = tangential(0)
        for z in range(count):
            far = tangential(z+1)
            # TM changes normal E sign on reflection. Use staggered E_z.
            normal = d[:,2]*(p/r)*tm*(left[1]*np.exp(phase*(z+.5))
                                        -right[1]*np.exp(phase*(count-z-.5)))
            yield e.imag*((prev+far)/2+work(normal,1,1))
            prev = far


def resolve(*, bank, weights, first, shape):
    """Mix a frozen basis coherently and map local support dissipation."""
    import numpy as np
    summary,_ = yee_stack.reweight(bank=bank,mixtures={"drive":weights})
    if (summary.get("support")!="absorbing" or len(first)!=2 or len(shape)!=2
            or any(type(i)!=int for i in first) or any(type(i)!=int or not 1<=i<=24 for i in shape)):
        raise ValueError("supply absorbing support and integer xy origin and positive shape <= 24")
    depth = summary["depths_cells"][-1]
    if depth!=int(depth):
        raise ValueError("last depth must be a whole number of pitches")
    counts = [r["cells"] for r in summary["layers"][:-1]]+[int(depth)]
    state = bank["payload"]["state"]
    points = np.array([v[:2] for v,_ in state["keys"]])/2
    low = np.array(first)-.5
    if sum(counts)>24 or np.ptp(np.vstack((points,low,low+shape)),axis=0).max()>24:
        raise ValueError("keep total depth and transverse spans within 24 pitches")
    coeff = yee_modes._complex([weights[name] for name in state["names"]])
    dx = summary["pitch_nm"]*1e-9
    factor = 2*state["center"]*dx**2*state["t"]/(MU*C)
    heat = factor*np.array(list(_intensity(state,summary,coeff,first,shape,counts)))
    e = summary["energy"]["drive"]
    integrated = np.array(e["layer_heat_J_Hz"]+[sum(e["depth_heat_J_Hz"])])
    local = np.array([v.sum() for v in np.split(heat,np.cumsum(counts)[:-1])])
    # Material edges precede source-only edges, in input-cell assembly order.
    case = bank["payload"]["case"]
    material = yee_current._Material(case["cells"],case["shape"],backend="fft")
    total = yee_modes._complex(state["total"])@coeff
    dt = summary["dt_s"]
    omega = 2*np.sin(math.pi*C*dt/(case["wavelength_nm"]*1e-9))/dt
    cell_heat = yee_current._cell_heat(material,state["t"],omega,state["center"],dx,total)
    origin = (np.r_[low,summary["interface"]-.5]*dx).tolist()
    return dict(status="computed",summary=summary,counts=counts,origin_m=origin,
                spacing_m=[dx]*3,heat_J_Hz=heat.tolist(),
                cell_ijk=[cell["ijk"] for cell in case["cells"]],cell_heat_J_Hz=cell_heat.tolist(),
                window_J_Hz=local.tolist(),outside_J_Hz=(integrated-local).tolist())


def project(*, volume, grid, bandwidth_Hz, repetition_Hz, include_cells=False):
    """Report mapped generation and signed residual powers, without a thermal solve."""
    return _project(volume,grid,bandwidth_Hz,repetition_Hz,include_cells)[0]


def _cell_overlaps(grid,spacing,sites):
    """Sparse receiver indices (x fastest) and source-volume fractions."""
    import numpy as np
    for site in sites:
        terms = []
        for axis,n in enumerate(grid["shape"]):
            edge = (grid["origin_m"][axis]+np.arange(n+1)*grid["spacing_m"][axis])/spacing[axis]
            frac = np.diff(np.clip(edge-site[axis]+.5,0.,1.))
            terms.append((np.flatnonzero(frac),frac[frac>0]))
        x,y,z = terms
        ids = x[0]+grid["shape"][0]*(y[0][:,None]+grid["shape"][1]*z[0][:,None,None])
        yield ids.ravel(),np.einsum("i,j,k->kji",x[1],y[1],z[1]).ravel()


def _matrices(grid,origin,spacing,dims):
    import numpy as np
    shape = grid["shape"]
    if (grid["frame"]!="bench" or "generation_W_m3" in grid or len(shape)!=3
            or any(type(n)!=int or n<1 for n in shape)
            or len(grid["origin_m"])!=3 or not all(map(math.isfinite,grid["origin_m"]))
            or len(grid["spacing_m"])!=3 or any(not 0<v<math.inf for v in grid["spacing_m"])):
        raise ValueError("supply a registered thermal grid")
    matrices = []
    for i,n in enumerate(dims):
        h = spacing[i]
        a = np.arange(n)
        b = ((grid["origin_m"][i]-origin[i])+
             np.arange(shape[i]+1)*grid["spacing_m"][i])/h
        matrices.append(np.maximum(0.,np.minimum(a+1,b[1:,None])-np.maximum(a,b[:-1,None])))
    return matrices


def _project(volume,grid,bandwidth_Hz,repetition_Hz,include_cells=False):
    """Uniform optical voxels to piecewise-constant registered target cells."""
    import numpy as np
    if not 0<bandwidth_Hz<math.inf or not 0<repetition_Hz<math.inf:
        raise ValueError("supply positive spectral and pulse weights")
    scale = bandwidth_Hz*repetition_Hz
    watts = np.asarray(volume["heat_J_Hz"])*scale
    matrices = _matrices(grid,volume["origin_m"],volume["spacing_m"],watts.shape[::-1])
    x,y,z = matrices
    mapped = np.einsum("ai,bj,ck,kji->cba",x,y,z,watts,optimize=True)
    energy = volume["summary"]["energy"]["drive"]
    missed = watts.sum()-mapped.sum()
    outside = sum(volume["outside_J_Hz"])*scale
    tail = energy["tail_heat_J_Hz"]*scale
    voxel = energy["voxel_heat_J_Hz"]*scale
    if type(include_cells)!=bool:
        raise ValueError("include_cells must be boolean")
    extra = {}
    unmapped = voxel
    if include_cells:
        if len(volume["cell_ijk"])!=len(volume["cell_heat_J_Hz"]):
            raise ValueError("supply one heat value per occupied cell")
        deposited = np.zeros(mapped.size)
        fractions = []
        overlaps = _cell_overlaps(grid,volume["spacing_m"],volume["cell_ijk"])
        for heat,(ids,frac) in zip(volume["cell_heat_J_Hz"],overlaps):
            deposited[ids] += heat*scale*frac
            fractions.append(float(frac.sum()))
        mapped += deposited.reshape(mapped.shape)
        local = math.fsum(volume["cell_heat_J_Hz"])*scale
        extra = dict(mapped_voxel_W=deposited.sum(),missed_voxel_W=local-deposited.sum(),
                     voxel_residual_W=voxel-local,cell_coverage=fractions)
        unmapped -= deposited.sum()
    return dict(**extra,grid=dict(grid,generation_W_m3=(mapped.ravel()/math.prod(grid["spacing_m"])).tolist()),
                mapped_W=mapped.sum(),missed_grid_W=missed,outside_W=outside,tail_W=tail,
                voxel_W=voxel,unassigned_W=outside+tail+unmapped+missed,
                source_W=energy["source_J_Hz"]*scale,vacuum_W=energy["vacuum_J_Hz"]*scale,
                balance_W=energy["balance_J_Hz"]*scale),matrices


def steady(*, case, weights, first, shape, grid, bandwidth_Hz, repetition_Hz,
           laws, max_steps, tolerance_K):
    """Thermal fixed point with layer means and free axial expansion."""
    channel = dict(case=case,weights=weights,bandwidth_Hz=bandwidth_Hz,laws=laws)
    result = band(bins=[channel],first=first,shape=shape,grid=grid,repetition_Hz=repetition_Hz,
                  max_steps=max_steps,tolerance_K=tolerance_K)
    for row in result["history"]:
        row["layers"] = row.pop("bin_layers")[0]
        row.pop("bin_mapped_W")
    if "bins" in result:
        result["volume"] = result.pop("bins")[0]["volume"]
    return result


def _registration(channel):
    case,laws = channel["case"],channel["laws"]
    layers = case["layers"]
    if (not laws or len(laws)!=len(layers) or laws[-1].get("expansion_per_K",0)
            or case.get("support")!="absorbing" or ("weights" in channel)==("network" in channel)):
        raise ValueError("absorbing bank, laws for all media, finite expansion and either weights or network")
    return (case["pitch_nm"],case["interface"],case["depths_cells"][-1],
            [l.get("cells") for l in layers],
            [(l["reference_K"],l.get("expansion_per_K",0)) for l in laws])


def _evaluate(channel,means,first,shape):
    case = channel["case"]
    layers, errors = [],[]
    for row,law,temp in zip(case["layers"],channel["laws"],means):
        lo,hi = law["valid_K"]
        if not 0<lo<=temp<=hi<math.inf:
            return dict(status="outside_temperature_range",mean_K=means)
        delta = temp-law["reference_K"]
        e = yee_layers.permittivity(row)+delta*complex(*law["depsilon_per_K"])
        updated = dict(epsilon_r=[e.real,e.imag])
        if "cells" in row:
            width = row["cells"]*(1+delta*law.get("expansion_per_K",0))
            if width<.5:
                return dict(status="unresolved_thickness")
            updated["cells"] = round(width)
            errors.append((round(width)-width)*case["pitch_nm"])
        layers.append(updated)
    bank = yee_stack.freeze(**dict(case,layers=layers))
    if bank["status"]!="computed":
        return dict(status=bank["status"],layers=layers)
    result = dict(status="computed",layers=layers,snap_error_nm=errors,bandwidth_Hz=channel["bandwidth_Hz"])
    if "network" in channel:
        from .yee_feedback import terminate
        terminal = terminate(bank=bank,**channel["network"])
        if terminal["status"]!="computed":
            return dict(status=terminal["status"],terminal=terminal,layers=layers)
        weights = terminal["mixtures"]["loaded"]
        result.update(terminal=terminal)
    else:
        weights = channel["weights"]
    result["volume"] = resolve(bank=bank,weights=weights,first=first,shape=shape)
    return result


def band(*, bins, first, shape, grid, repetition_Hz, max_steps, tolerance_K):
    """Sum distinct frequency bins before the common steady thermal solve."""
    import numpy as np
    from os_physics import solve
    if (not bins or type(max_steps)!=int or max_steps<1 or not 0<tolerance_K<math.inf
            or len({b["case"]["wavelength_nm"] for b in bins})!=len(bins)):
        raise ValueError("supply distinct wavelengths and positive stopping settings")
    registration = _registration(bins[0])
    if any(_registration(b)!=registration for b in bins[1:]):
        raise ValueError("use common support dimensions, reference temperatures and expansion laws")
    case,laws = bins[0]["case"],bins[0]["laws"]
    means = [law["reference_K"] for law in laws]
    history = []
    for step in range(max_steps):
        rows = []
        for i,b in enumerate(bins):
            row = _evaluate(b,means,first,shape)
            if row["status"]!="computed":
                return dict(row,history=history,failed_bin=i)
            m,(x,y,z) = _project(row["volume"],grid,b["bandwidth_Hz"],repetition_Hz)
            row["power"] = {k:v for k,v in m.items() if k!="grid"}
            density = np.asarray(m["grid"]["generation_W_m3"])
            total = density if not rows else total+density
            rows.append(row)
        mapping = {k:math.fsum(r["power"][k] for r in rows) for k in rows[0]["power"]}
        mapping["grid"] = dict(grid,generation_W_m3=total.tolist())
        result = dict(history=history,bins=rows,mapping=mapping,repetition_Hz=repetition_Hz)
        if any(abs(m.sum(axis=0)-1).max()>1e-10 for m in (x,y,z)):
            return dict(result,status="incomplete_coverage")
        thermal = solve(dict(kind="thermal",grid=mapping["grid"]))
        result["thermal"] = thermal
        field = np.array(thermal["temperature_K"]).reshape(grid["shape"][::-1])
        profile = z.T@(y.sum(axis=1)@field@x.sum(axis=1))/math.prod(shape)
        counts = rows[0]["volume"]["counts"]
        update = [float(v.mean()) for v in np.split(profile,np.cumsum(counts)[:-1])]
        residual = max(abs(a-b) for a,b in zip(means,update))
        history.append(dict(bin_layers=[r["layers"] for r in rows],snap_error_nm=rows[0]["snap_error_nm"],
                            input_K=means,mean_K=update,bin_mapped_W=[r["power"]["mapped_W"] for r in rows],
                            residual_K=residual,mapped_W=mapping["mapped_W"]))
        for i,b in enumerate(bins):
            if any(not law["valid_K"][0]<=t<=law["valid_K"][1] for law,t in zip(b["laws"],update)):
                return dict(result,status="outside_temperature_range",failed_bin=i)
        next_counts = [round(row["cells"]*(1+(t-law["reference_K"])*law.get("expansion_per_K",0)))
                       for row,law,t in zip(case["layers"][:-1],laws,update)]
        if residual<=tolerance_K and next_counts==counts[:-1]:
            return dict(result,status="converged")
        means = update
    return dict(result,status="unresolved")


def example():
    case = yee_stack.example()
    case.pop("windows")
    case.update(support="absorbing",depths_cells=[1,2,4],
                layers=[dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[2,.4])])
    grid = dict(frame="bench",origin_m=[-81e-9,-83e-9,270e-9],spacing_m=[84e-9,90e-9,80e-9],
                shape=[5,5,5],k_W_mK=1,faces={"z+":dict(temperature_K=300)})
    law = dict(reference_K=300,valid_K=[290,360],depsilon_per_K=[.01,.001])
    return dict(case=case,weights=dict(x=[1e4,0],y=[0,5e3]),first=[-1,-1],shape=[8,8],
                bandwidth_Hz=1e14,repetition_Hz=1e8,grid=grid,laws=[dict(law,expansion_per_K=.001),law],
                max_steps=8,tolerance_K=1e-5)


def band_example():
    job = example()
    a = {key:job.pop(key) for key in ("case","weights","laws","bandwidth_Hz")}
    lead = dict(length_nm=100,beta_nm_inv=[.015,.001])
    network = dict(segments=[lead,lead],drive_sqrt_J_Hz=[[8e-15,0],[0,2e-15]],
                   reflection=[[[0,0],[.6,0]],[[.6,0],[0,0]]],
                   transmission=[[[.8,0],[0,0]],[[0,0],[.8,0]]])
    b = dict(case=dict(a["case"],wavelength_nm=600,
                       layers=[dict(epsilon_r=[2.9,.35],cells=3),dict(epsilon_r=[1.9,.3])]),
             network=network,bandwidth_Hz=6e13,
             laws=[dict(l,depsilon_per_K=[-.005,.001]) for l in a["laws"]])
    return dict(job,bins=[a,b])


if __name__=="__main__":
    demo,action = (band_example,band) if "--band" in sys.argv[1:] else (example,steady)
    json.dump(demo() if "--example" in sys.argv[1:] else action(**json.load(sys.stdin)),
              sys.stdout,allow_nan=False)
