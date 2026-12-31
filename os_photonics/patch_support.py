"""Thermal-grid integration and flat support feedback for finite emitters."""
import cmath
import math

from . import patch_beam, patch_thermal, yee_layers, yee_volume
from .rcwa import _index, _real, np


def _domain(case, grid, origin):
    """Enclose the thermal support with Yee cells and retain the user ROI."""
    h = _real(case["pitch_nm"])*1e-9
    # Validate bench registration, even when the first optical solve fails.
    list(patch_thermal._map([], grid, origin))
    low = (np.array(grid["origin_m"])-origin)/h
    high = low + np.array(grid["spacing_m"])*grid["shape"]/h
    first, shape, depth = case["first"], case["shape"], case["depth"]
    if (len(first)!=2 or len(shape)!=2 or any(type(x)!=int for x in first)
            or any(type(n)!=int or n<1 for n in shape) or type(depth)!=int or depth<1):
        raise ValueError("expected integer ROI with positive extent")
    layers = case["lines"][0]["support"]
    yee_layers.check(layers, absorbing=True)
    cuts = np.cumsum([0]+[layer["cells"] for layer in layers[:-1]])
    bottom = int(cuts[-1])+depth
    if (np.any(low>np.r_[first,0]+1e-10)
            or np.any(high<np.r_[np.add(first,shape),bottom]-1e-10)):
        raise ValueError("thermal grid must include the original support window")
    start = np.floor(low[:2]+1e-10).astype(int)
    stop = np.ceil(high-1e-10).astype(int)
    size = (stop[:2]-start).tolist()
    enlarged = dict(case,first=start.tolist(),shape=size,depth=int(stop[2]-cuts[-1]))
    if np.any(start < -12) or np.any(stop>[12,12,24]):
        raise ValueError("thermal support exceeds transverse ±12 or depth 24 pitches")
    matrices = yee_volume._matrices(grid,np.array(origin)+np.r_[start,0]*h,
                                    [h]*3,[*size,int(stop[2])])
    # Layer-mean temperatures on the physical thermal footprint only.
    planes = low[2]+np.arange(grid["shape"][2]+1)*grid["spacing_m"][2]/h
    bounds = np.r_[cuts,high[2]]
    thickness = np.diff(bounds)*h
    weights = np.diff(np.clip((planes[None,:]-bounds[:-1,None])/
                              np.diff(bounds)[:,None],0,1),axis=1)
    x,y = np.subtract(first,start)
    roi = (slice(0,bottom),slice(y,y+shape[1]),slice(x,x+shape[0]))
    return enlarged, matrices, thickness, weights, roi, cuts


def _mechanics(layers, temps, thickness, mount):
    """Common biaxial strain, zero curvature, linear restraint per unit width."""
    free = np.array([l["alpha_per_K"]*(t-l["reference_K"]) for l,t in zip(layers,temps)])
    modulus = np.array([l["E_Pa"]/(1-l["nu"]) for l in layers])
    rigidity = thickness*modulus
    spring = mount["restraint_N_m"]
    strain = float(rigidity@free/(rigidity.sum()+spring))
    stress = modulus*(strain-free)
    return dict(strain=strain,free_strain=free.tolist(),stress_Pa=stress.tolist(),
                thickness_m=thickness.tolist(),restraint_load_N_m=spring*strain,
                balance_N_m=float(thickness@stress+spring*strain))


def _hot(case, laws, layers, mount, used, mechanics):
    hot = patch_beam._return(case,laws,used[:len(laws)])
    for law,box in zip(laws,hot["boxes"]):
        shift = (np.array(law["anchor_nm"][:2])-mount["center_nm"])*mechanics["strain"]
        for corner in ("low_nm","high_nm"):
            box[corner][:2] = (box[corner][:2]+shift).tolist()
    for line,ref in zip(hot["lines"],case["lines"]):
        line["support"] = []
        for layer,law,temp,stress in zip(ref["support"],layers,used[len(laws):],
                                         mechanics["stress_Pa"]):
            n = cmath.sqrt(yee_layers.permittivity(layer))
            n += complex(law["dn_per_K"],law["dk_per_K"])*float(temp-law["reference_K"])
            n += law["dn_per_Pa"]*stress
            eps = _index([n.real,n.imag])**2
            line["support"].append(dict(layer,epsilon_r=[eps.real,eps.imag]))
    return hot


def _integrate(optical, level, matrices, roi, cuts):
    x,y,z = matrices
    ledgers = []
    watts = np.zeros((len(z),len(y),len(x)))
    for row in optical["results"]:
        data = row[level]
        state = data["states"]["total"]
        window = np.asarray(state["window_W"])
        mapped = np.einsum("ai,bj,ck,kji->cba",x,y,z,window,optimize=True)
        watts += mapped
        # Separate full-plane flux differences from clipping the outer Yee cells.
        powers = np.array([*state["layer_W"],state["halfspace_W"]-state["tail_W"]])
        clips = np.array([p.sum() for p in np.split(window,cuts[1:])])
        outside = powers-clips
        fringe = float(window.sum()-mapped.sum())
        tail = state["tail_W"]
        before = float(window[roi].sum())
        deep = float(np.einsum("kji,i,j,k",window[roi[0].stop:],x.sum(0),y.sum(0),
                               z.sum(0)[roi[0].stop:]))
        missing = float(outside.sum()+fringe+tail)
        mismatch = data["source_W"]-state["vacuum_W"]-sum(data["part_W"])-mapped.sum()-missing
        ledgers.append(dict(support_W=state["support_W"],original_window_W=before,
                            added_lateral_W=float(mapped.sum()-before-deep),added_depth_W=deep,
                            mapped_support_W=float(mapped.sum()),fringe_W=fringe,
                            outer_layer_W=outside.tolist(),tail_W=tail,unassigned_W=missing,
                            absolute_unassigned_W=float(abs(outside).sum()+abs(fringe)+abs(tail)),
                            balance_W=float(mismatch)))
    sums = {k:math.fsum(r[k] for r in ledgers) for k in ledgers[0] if k!="outer_layer_W"}
    return watts,dict(sums,lines=ledgers)


def solve(*,case,grid,origin_m,laws,support_laws,mount,max_steps,tolerance_K,
          relaxation=1.,max_omitted_W=None):
    """Iterate stripe and support mean temperatures on a fixed finite network."""
    return _iterate(case,grid,origin_m,laws,support_laws,mount,max_steps,tolerance_K,
                    relaxation,max_omitted_W)


def _iterate(case,grid,origin_m,laws,support_laws,mount,max_steps,tolerance_K,
             relaxation,max_omitted_W,geometry=None):
    from os_physics import solve as thermal
    _real(tolerance_K)
    if max_omitted_W is not None and _real(max_omitted_W,False)<0:
        raise ValueError("expected nonnegative omission budget")
    if (type(max_steps)!=int or max_steps<1 or _real(relaxation)>1 or not case["lines"]
            or len(laws)!=len(case["boxes"]) or not laws or not support_laws
            or any(len(l["indices"])!=len(laws) or len(l["support"])!=len(support_laws)
                   for l in case["lines"])):
        raise ValueError("supply positive budgets, one law per box and support layer")
    if (_real(mount["restraint_N_m"],False)<0 or len(mount["center_nm"])!=2
            or not all(map(math.isfinite,mount["center_nm"]))):
        raise ValueError("use a nonnegative restraint and in-plane mount centre")
    all_laws = [*laws,*support_laws]
    for i,law in enumerate(all_laws):
        a,b = law["valid_K"]
        if not 0<a<=law["reference_K"]<=b<math.inf:
            raise ValueError("invalid temperature limits")
        for name in ("dn_per_K","dk_per_K"):
            _real(law[name],False)
        if i<len(laws) and geometry is None:
            for name in ("alpha_per_K","anchor_nm"):
                if len(law[name])!=3 or not all(map(math.isfinite,law[name])):
                    raise ValueError("expected three finite components")
        else:
            _real(law["E_Pa"])
            _real(law["alpha_per_K"],False)
            _real(law["dn_per_Pa"],False)
            if not -1<law["nu"]<.5:
                raise ValueError("invalid isotropic Poisson ratio")
    expanded, matrices, thickness, weights, roi, cuts = _domain(case,grid,origin_m)
    used = np.array([l["reference_K"] for l in all_laws],float)
    history = []
    common = dict(history=history,cold_case=case,origin_m=origin_m,laws=laws,
                  support_laws=support_laws,mount=mount,max_steps=max_steps,
                  tolerance_K=tolerance_K,relaxation=relaxation,max_omitted_W=max_omitted_W,
                  thermal_domain="finite_grid",grid_refinement_verified=False)
    for _ in range(max_steps):
        if geometry is None:
            mechanics = _mechanics(support_laws,used[len(laws):],thickness,mount)
            hot = _hot(expanded,laws,support_laws,mount,used,mechanics)
            owners = list(range(len(laws)))
            boundaries = cuts
        else:
            hot,mechanics,owners,boundaries = geometry(
                expanded,laws,support_laws,mount,used,thickness,grid,origin_m)
        optical = patch_beam.solve(**hot)
        report = dict(common,optical=optical,mechanics=mechanics,used_K=used.tolist())
        if geometry is not None:
            report.update(box_owner=owners,optical_domain="infinite_planar_stack_plus_finite_relief")
        if optical["status"]!="within_tolerance":
            return dict(report,status="unresolved_optical")
        coarse,previous = _integrate(optical,"coarse",matrices,roi,boundaries)
        watts,ledger = _integrate(optical,"fine",matrices,roi,boundaries)
        ledger.update(mapped_change_W=float(abs(watts-coarse).sum()),
                      coarse_absolute_unassigned_W=previous["absolute_unassigned_W"])
        report.update(ledger=ledger)
        if max_omitted_W is not None and max(previous["absolute_unassigned_W"],
                                              ledger["absolute_unassigned_W"])>max_omitted_W:
            return dict(report,status="outside_window_budget")
        parts = optical["parts"]
        overlaps = list(patch_thermal._map(parts,grid,origin_m))
        coverage = [float(w.sum()) for _,w in overlaps]
        if any(abs(v-1)>1e-10 for v in coverage):
            return dict(report,status="incomplete_coverage",coverage=coverage)
        power = watts.flatten()
        for value,(ids,w) in zip(optical["part_W"],overlaps):
            power[ids] += value*w
        heated = dict(grid,generation_W_m3=(power/math.prod(grid["spacing_m"])).tolist())
        result = thermal(dict(kind="thermal",grid=heated))
        # Grid face fluxes can add external power. Keep them separate from
        # net heat removed by temperature, convection or radiative baths.
        generation = math.fsum(result["power_W"])
        removed = math.fsum(result["environment_W"])+math.fsum(result["sink_W"])
        ledger.update(mapped_W=float(power.sum()),boundary_input_W=generation-float(power.sum()),
                      removed_W=removed,thermal_balance_W=generation-removed)
        field = np.array(result["temperature_K"])
        totals,volumes = np.zeros((2,len(laws)+1))
        for p,(ids,w) in zip(parts,overlaps):
            i = owners[p["box"]]
            volumes[i] += p["volume_nm3"]
            totals[i] += p["volume_nm3"]*(field[ids]@w)
        means = weights@field.reshape(watts.shape).mean(axis=(1,2))
        if geometry is not None:
            # Surface relief belongs to the first support medium.
            base = thickness[0]*math.prod(grid["spacing_m"][:2])*math.prod(grid["shape"][:2])*1e27
            means[0] = (means[0]*base+totals[-1])/(base+volumes[-1])
            ledger["relief_W"] = math.fsum(v for p,v in zip(parts,optical["part_W"])
                                            if owners[p["box"]]==len(laws))
            ledger["stripe_W"] = math.fsum(optical["part_W"])-ledger["relief_W"]
        proposal = np.r_[totals[:-1]/volumes[:-1],means]
        residual = float(abs(proposal-used).max())
        report.update(grid=heated,thermal=result)
        history.append(dict(used_K=used.tolist(),proposal_K=proposal.tolist(),residual_K=residual,
                            mapped_W=float(power.sum()),patch_W=sum(optical["part_W"]),
                            mapped_support_W=ledger["mapped_support_W"],
                            unassigned_W=ledger["unassigned_W"],strain=mechanics["strain"]))
        if any(not law["valid_K"][0]<=x<=law["valid_K"][1] for x,law in zip(proposal,all_laws)):
            return dict(report,status="outside_temperature_range")
        if residual<=tolerance_K:
            return dict(report,status="converged")
        used += relaxation*(proposal-used)
    return dict(report,status="unresolved")


def example():
    args = patch_beam.hot_example()
    args["grid"].update(origin_m=[-180e-9,-180e-9,-45e-9],spacing_m=[50e-9,60e-9,45e-9],
                        shape=[8,6,9])
    args.update(mount=dict(center_nm=[0.,0.],restraint_N_m=1e4),
                support_laws=[dict(reference_K=300.,valid_K=[295.,320.],E_Pa=E,nu=.25,
                                   alpha_per_K=alpha,dn_per_K=.002,dk_per_K=.0002,
                                   dn_per_Pa=1e-11)
                              for E,alpha in ((80e9,3e-5),(40e9,1e-5))])
    return args
