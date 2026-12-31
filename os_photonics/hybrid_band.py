"""Reference-aligned whole-plane guide scattering at discrete frequencies."""
from fractions import Fraction
import json
import math
import sys

from .hybrid_facet import np, solve as facet, _positive, _pair_complex
from .touchstone import _hz


def _align(reference, current, groups):
    """Rotate only within a repeated eigenvalue on the same end."""
    transform = np.eye(len(current))
    scores = []
    start = 0
    for width in groups:
        block = slice(start, start + width)
        a, b = (np.column_stack(v[block]) for v in (reference, current))
        qa, qb = (np.linalg.qr(m)[0] for m in (a, b))
        scores.append(float(np.linalg.svd(qa.T @ qb, compute_uv=False)[-1]))
        u, _, vt = np.linalg.svd(b.T @ a)
        transform[block, block] = u @ vt
        start += width
    return transform, scores


def _compatible(groups, signature):
    return all(sum(w)==sum(v) and set(np.cumsum(w))<=set(np.cumsum(v))
               for w,v in zip(groups,signature))


def _cross_basis(a,b,sector):
    """L2 overlap of transverse H functions with unequal counts and scales."""
    from .hybrid_facet import _hermite

    n,m = a["terms"],b["terms"]
    # With x = u / sqrt((sa^-2+sb^-2)/2) the remaining polynomial
    # degree is at most 2*(n+m)-2. Hermite quadrature integrates it.
    u,w = np.polynomial.hermite.hermgauss(n+m)
    axes = []
    for sa,sb in zip(a["scale_nm"],b["scale_nm"]):
        scale = math.sqrt(2/(sa**-2+sb**-2))
        x = np.vstack(_hermite(n,u*(scale/sa)))
        y = np.vstack(_hermite(m,u*(scale/sb)))
        axes.append(((x*(w*np.exp(u*u))) @ y.T)*(scale/math.sqrt(sa*sb)))
    if sector=="both":
        return np.kron(np.eye(2),np.kron(*axes))
    blocks = [np.kron(*(ax[:n,:m] for ax in axes)),np.kron(*(ax[n:,m:] for ax in axes))]
    if sector=="Ex":
        blocks.reverse()
    zero = np.zeros_like(blocks[0])
    return np.block([[blocks[0],zero],[zero,blocks[1]]])


def _refinement(report, traces, groups, minimum):
    fine = report["fine"]
    out = {}
    for name in ("base","wide"):
        trial = report[name]
        signature = [d["multiplicities"] for d in trial["diagnostics"]]
        info = out[name] = dict(port_counts=list(map(sum,signature)))
        if not _compatible(groups,signature):
            info.update(status="incompatible_subspaces")
            continue
        cross = _cross_basis(fine,trial,report["polarization"])
        rotation = np.eye(len(fine["ports"]))
        scores = []
        start = 0
        for width in sum(groups,[]):
            block = slice(start,start+width)
            a,b = (np.column_stack(traces[key][block]) for key in ("fine",name))
            qa,qb = (np.linalg.qr(x)[0] for x in (a,b))
            scores.append(float(np.linalg.svd(qa.T @ cross @ qb,compute_uv=False)[-1]))
            u,_,vt = np.linalg.svd(b.T @ cross.T @ a)
            rotation[block,block] = u @ vt
            start += width
        info["min_cosines"] = scores
        if min(scores)<minimum:
            info.update(status="weak_overlap")
            continue
        delta = np.array(_rotate(trial["S"],rotation))-fine["S"]
        info.update(status="matched",local_from_fine=rotation.tolist(),
                    spectral_norm_S_change=float(np.linalg.norm(delta[:,:,0]+1j*delta[:,:,1],2)))
    return out


def _assign(reference,current,signature):
    """Assign reference labels to local eigenspaces, excluding within-block permutations."""
    from scipy.optimize import linear_sum_assignment
    transform = np.zeros((len(current),len(current)))
    order = []
    scores = []
    margins = []
    start = 0
    for groups in signature:
        n = sum(groups)
        if not n:
            continue
        a = np.column_stack(reference[start:start+n])
        b = np.column_stack(current[start:start+n])
        unit = a/np.linalg.norm(a,axis=0)
        blocks = []
        costs = np.empty((n,n))
        j = 0
        for width in groups:
            block = slice(j,j+width)
            blocks.append(block)
            q = np.linalg.qr(b[:,block])[0]
            costs[block] = -np.sum((q.T @ unit)**2,axis=0)
            j += width
        indices,labels = linear_sum_assignment(costs)
        optimum = costs[indices,labels].sum()
        order.extend((start+np.argsort(labels)).tolist())
        for block in blocks:
            selected = labels[block]
            if len(blocks)>1:
                for label in selected:
                    other = costs.copy()
                    other[block,label] = np.inf
                    margins.append(float(other[linear_sum_assignment(other)].sum()-optimum))
            rotation,cosine = _align(a[:,selected].T,b[:,block].T,[len(selected)])
            transform[start+block.start:start+block.stop,start+selected] = rotation
            scores.extend(cosine)
        start += n
    return transform,scores,order,min(margins,default=None)


def _retain(reference,current,groups,signature,counts,minimum,regroup=False):
    """Match whole anchor blocks only if the threshold identifies unique local blocks."""
    selected,order,scores = [],[],[]
    start = local = 0
    for original,available,count in zip(groups,signature,counts):
        used = 0
        for width in original:
            if used == count:
                break
            if used+width>count:
                return "split_reference_block"
            ref = reference[start+used:start+used+width]
            candidates = []
            j = local
            boundaries = np.cumsum(available)+local
            for size in available:
                if size==width or (regroup and j+width in boundaries):
                    rotation,score = _align(ref,current[j:j+width],[width])
                    if score[0]>=minimum:
                        candidates.append((j,rotation,score[0]))
                j += size
            if not candidates:
                return "missing_matched_block"
            if len(candidates)>1 or set(range(candidates[0][0],candidates[0][0]+width)).intersection(order):
                return "ambiguous_assignment"
            j,rotation,score = candidates[0]
            selected.append(np.eye(len(current))[:,j:j+width] @ rotation)
            order.extend(range(j,j+width))
            scores.append(score)
            used += width
        if used<count:
            return "missing_reference_block"
        start += sum(original)
        local += sum(available)
    return np.column_stack(selected),scores,order


def _project_waves(reference,current,groups,signature,waves,anchor):
    """Fixed plane receiver in the local guided span, no eigenvalue assignment."""
    width = sum(map(len,waves.values()))
    result = np.zeros((len(current),width))
    scores = []
    old = new = start = 0
    for side,original,available in zip(("left","right"),groups,signature):
        count = len(waves[side])
        m,n = sum(original),sum(available)
        if count:
            launch = np.asarray(waves[side])
            if launch.dtype.kind not in "fiu" or not np.isfinite(launch).all():
                raise ValueError("expected finite real coefficients or [real,imag] pairs")
            if launch.shape==(count,m,2):
                launch = launch[:,:,0]+1j*launch[:,:,1]
                if not np.iscomplexobj(result):
                    result = result.astype(complex)
            else:
                launch = launch.astype(float)
            if (launch.shape!=(count,m) or not np.allclose(
                    launch @ launch.conj().T,np.eye(count),rtol=0,atol=1e-12)):
                raise ValueError("supply orthonormal rows over the anchor ports on each end")
            if n<count:
                return "insufficient_guided_rank"
            target = np.column_stack(reference[old:old+m]) @ launch.T
            basis = np.column_stack(current[new:new+n])
            if anchor:
                transform = launch.T
                score = 1.
            else:
                # First project physical H traces, then take the nearest
                # power isometry in native wave coordinates.
                coefficients,_,rank,_ = np.linalg.lstsq(basis,target,rcond=None)
                if rank<n or np.linalg.matrix_rank(coefficients)<count:
                    return "unresolved_projection"
                u,_,vt = np.linalg.svd(coefficients,full_matrices=False)
                transform = u @ vt
                a,b = (np.linalg.qr(v)[0] for v in (target,basis @ transform))
                score = float(np.linalg.svd(a.conj().T @ b,compute_uv=False)[-1])
            result[new:new+n,start:start+count] = transform
            scores.append(score)
        old += m
        new += n
        start += count
    return result,scores


def _residual_outputs(trial,rotation):
    """Express the orthogonal guided remainder in the original power basis."""
    matrix = np.array([[complex(*z) for z in row] for row in trial["S"]])
    outgoing = matrix @ rotation
    residual = outgoing-rotation @ (rotation.conj().T @ outgoing)
    return [dict(native_index=i,side=p["side"],S=list(map(_pair_complex,row)))
            for i,(p,row) in enumerate(zip(trial["ports"],residual))]


def _other_outputs(trial,rotation,order):
    rows = []
    for i,(port,values) in enumerate(zip(trial["ports"],trial["S"])):
        if i not in order:
            amplitudes = np.array([complex(*z) for z in values]) @ rotation
            rows.append(dict(native_index=i,side=port["side"],S=list(map(_pair_complex,amplitudes))))
    return rows


def _rotate(matrix, transform):
    values = np.array([[complex(*z) for z in row] for row in matrix])
    return [list(map(_pair_complex, row)) for row in transform.conj().T @ values @ transform]


def _move_planes(trial, wave, facets, planes):
    """Translate all native guided inputs and outputs before reduction."""
    distance = dict(left=facets[0]-planes[0],right=planes[1]-facets[1])
    angles = [math.tau*p["n_eff"]*distance[p["side"]]/wave for p in trial["ports"]]
    if not all(map(math.isfinite,angles)):
        raise ValueError("nonfinite lead phase")
    phase = np.exp(1j*np.array(angles))
    matrix = np.array([[complex(*z) for z in r] for r in trial["S"]])
    moved = phase[:,None]*matrix*phase[None,:]
    return dict(trial,S=[list(map(_pair_complex,r)) for r in moved]),phase


def _materials(parameters, waves):
    """Resolve per-line material inputs using the installed film conventions."""
    from . import session
    from contextlib import nullcontext

    guides = [parameters["left"],parameters["right"]]+[layer["guide"] for layer in parameters.get("layers",[])]
    needed = any(isinstance(g[k],dict) for g in guides for k in ("n_core","n_clad"))
    needed = needed or any(isinstance(v,dict) for layer in parameters.get("layers",[])
                           for v in layer.get("column_index",[]))
    with (session() if needed else nullcontext()) as run:
        for wave in waves:
            if not needed:
                yield parameters,[],None
                continue
            evidence = []
            layers = [dict(layer,guide=dict(layer["guide"])) for layer in parameters.get("layers",[])]
            local = dict(parameters,left=dict(guides[0]),right=dict(guides[1]),layers=layers)
            issue = None
            for i,g in enumerate([local["left"],local["right"]]+[layer["guide"] for layer in layers]):
                for key,loss in (("n_core","k_core"),("n_clad","k_clad")):
                    spec = g[key]
                    if not isinstance(spec,dict):
                        continue
                    if i>=2 and loss in layers[i-2]:
                        raise ValueError("material supplies extinction, omit separate "+loss)
                    try:
                        value = run(dict(task="materials",material=spec,wavelengths_nm=[wave]))["result"]["samples"][0]
                    except ValueError as exc:
                        issue = str(exc)
                        break
                    evidence.append(dict(guide_index=i,field=key,sample=value))
                    g[key],k = value["index"]
                    if i<2 and k:
                        issue = "lossy exterior is unsupported"
                        break
                    if i>=2 and (k or "continuous_orders" not in layers[i-2]):
                        layers[i-2][loss] = k
                if issue:
                    break
            cache = {}
            for i,layer in enumerate(layers):
                if issue or "column_index" not in layer:
                    continue
                values = list(layer["column_index"])
                for j,spec in enumerate(values):
                    if not isinstance(spec,dict):
                        continue
                    key = json.dumps(spec,sort_keys=True)
                    if key not in cache:
                        try:
                            cache[key] = run(dict(task="materials",material=spec,
                                            wavelengths_nm=[wave]))["result"]["samples"][0]
                        except ValueError as exc:
                            issue = str(exc)
                            break
                    values[j] = cache[key]["index"]
                    evidence.append(dict(guide_index=i+2,field="column_index",column=j,sample=cache[key]))
                layer["column_index"] = values
            yield local,evidence,issue


def _leads(parameters,planes,leads):
    """Append finite leads for material evaluation without reindexing the device."""
    if (planes is None or not isinstance(leads,dict) or not leads
            or set(leads)-{"left","right"}):
        raise ValueError("exterior_leads requires exterior_planes_nm and left and/or right sections")
    layers = list(parameters.get("layers",[]))
    lengths = dict(left=-planes[0],right=planes[1]-sum(t["length_nm"] for t in layers))
    indices = {}
    for side in ("left","right"):
        if side not in leads:
            continue
        spec = leads[side]
        if (not isinstance(spec,dict) or set(spec)-{"photoelastic","guide","k_core","k_clad","shape","nodes","padding","column_index"}
                or lengths[side]<=0):
            raise ValueError("finite lead requires positive distance and optional guide, k_core, k_clad, shape, nodes, padding, column_index, photoelastic")
        indices[side] = len(layers)
        layers.append(dict({"guide":parameters[side]},**spec,length_nm=lengths[side]))
    return dict(parameters,layers=layers),indices


def register(*, report, reference, tolerance):
    """Fit per-end complex unitary maps from two exported hybrid H bases."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if type(tolerance) not in (float,int) or not 0<=tolerance<1:
        raise ValueError("supply a relative trace tolerance in [0,1)")

    def metadata(item):
        table = item["tables"][0]
        if (table["model"]!="hybrid_band" or item["power_unit"]!="W"
                or item["phase"]!="exp(-iwt)" or item["basis"]!="orthogonal_power_waves"):
            raise ValueError("require hybrid_band power waves")
        p = table["parameters"]
        return {k:p[k] for k in ("scale_nm","terms","polarization","left","right")}

    if metadata(report)!=metadata(reference):
        raise ValueError("require the same exterior guides and Hermite basis")

    def rows(item):
        result = {}
        for row in item["samples"]:
            f = Fraction(_hz(row["frequency_Hz"]))
            if f in result:
                raise ValueError("duplicate sample frequency")
            result[f] = row
        return result

    def coefficients(row):
        values = np.asarray(row.get("aligned_H"))
        if (values.ndim!=3 or values.shape[0]!=len(row["channels"]) or values.shape[2]!=2
                or values.dtype.kind not in "fiu" or not np.isfinite(values).all()):
            raise ValueError("supply aligned_H from save_traces=True")
        return (values[:,:,0]+1j*values[:,:,1]).T

    common = rows(reference)
    source = "hybrid_band.register: "+report["tables"][0]["source"]+" to "+reference["tables"][0]["source"]
    checks,maps = [],[]
    for f,row in rows(report).items():
        if row["status"]!="solved":
            continue
        target = common.get(f)
        check = dict(frequency_Hz=str(f),status="missing_reference")
        checks.append(check)
        if target is None or target["status"]!="solved":
            continue
        sides = [p["side"] for p in row["ports"]]
        if (sides!=[p["side"] for p in target["ports"]]
                or row["reference_planes_nm"]!=target["reference_planes_nm"]):
            check.update(status="incompatible_ports")
            continue
        basis,goal = coefficients(row),coefficients(target)
        transform = np.zeros((len(sides),len(sides)),complex)
        check.update(status="matched",relative_residual={})
        for side in ("left","right"):
            ids = [i for i,s in enumerate(sides) if s==side]
            if not ids:
                continue
            a,b = basis[:,ids],goal[:,ids]
            overlap = a.conj().T @ b
            if np.linalg.matrix_rank(overlap)<len(ids):
                check.update(status="unresolved_rank")
                break
            u,_,vh = np.linalg.svd(overlap)
            block = u @ vh
            residual = float(np.linalg.norm(a@block-b)/np.linalg.norm(b))
            check["relative_residual"][side] = residual
            if residual>tolerance:
                check.update(status="trace_mismatch")
                break
            transform[np.ix_(ids,ids)] = block
        if check["status"]=="matched":
            matrix = [list(map(_pair_complex,r)) for r in transform]
            maps.append(dict(source=source,frequency_Hz=str(f),native_channels=row["channels"],
                             common_channels=target["channels"],incident=matrix,outgoing=matrix))
    complete = bool(checks) and len(maps)==len(checks)
    return dict(status="matched" if complete else "unresolved",checks=checks,tolerance=tolerance,
                gauges=maps if complete else None)


def solve(*, source, frequencies_Hz, parameters, min_overlap, reference_ohm=50, assignment_gap=None, retain=None, project_waves=None,
          exterior_planes_nm=None, exterior_leads=None, save_traces=False, windows=(), subspaces=None, _cold=None):
    """Anchor labels at the highest frequency. No extrapolation over mode changes."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not isinstance(source, str) or not source.strip() or not _positive(reference_ohm)
            or not _positive(min_overlap) or min_overlap > 1 or not isinstance(parameters, dict)
            or set(parameters) - {"left_load","radiation_load","left","right","scale_nm","terms","polarization","layers"}
            or not isinstance(frequencies_Hz, list) or not frequencies_Hz):
        raise ValueError("require source, facet parameters, frequencies, positive ohms and overlap in (0,1]")
    if type(save_traces) is not bool:
        raise ValueError("save_traces must be boolean")
    if assignment_gap is not None and not _positive(assignment_gap):
        raise ValueError("positive assignment_gap required")
    if retain is not None and (assignment_gap is not None or not isinstance(retain,list)
            or len(retain)!=2 or any(type(x) is not int or x<0 for x in retain) or not sum(retain)):
        raise ValueError("supply [left,right] retained counts without assignment_gap")
    if project_waves is not None:
        if (assignment_gap is not None or retain is not None or not isinstance(project_waves,dict)
                or set(project_waves)!={"left","right"} or not any(project_waves.values())
                or any(not isinstance(rows,list) for rows in project_waves.values())):
            raise ValueError("supply left and right project_waves without retain or assignment_gap")
    if subspaces is not None:
        if (not isinstance(subspaces,list) or len(subspaces)!=2
                or any(not isinstance(a,list) or any(type(v) is not int or v<1 for v in a)
                       for a in subspaces)
                or not any(subspaces) or any(v is not None for v in (assignment_gap,project_waves))):
            raise ValueError("supply only [left,right] lists of subspace dimensions")
    frequencies = sorted(map(_hz, frequencies_Hz), key=Fraction, reverse=True)
    waves = [float(299792458000000000/Fraction(f)) for f in frequencies]
    if len(set(waves)) != len(waves):
        raise ValueError("frequencies must resolve distinct wavelengths")
    samples = []
    reference = None
    table = dict(source=source, model="hybrid_band", parameters=parameters, power_unit="W",
                 reference_ohm=str(Fraction(str(reference_ohm))))
    if subspaces is not None:
        table["subspaces"] = subspaces
    if _cold is not None:
        # The cold run has already chosen and aligned its retained groups.
        anchors = {r["frequency_Hz"]:r for r in _cold["samples"]}
        blocks = [[w for w,end in zip(side,np.cumsum(side)) if end<=count]
                  for side,count in zip(subspaces,retain)]
        table["thermal_anchor"] = dict(source=_cold["tables"][0]["source"],
            method="cold H per frequency",blocks=blocks)
    if save_traces:
        table["save_traces"] = True
    if exterior_planes_nm is not None:
        if (not isinstance(exterior_planes_nm,list) or len(exterior_planes_nm)!=2
                or any(type(z) not in (int,float) or not math.isfinite(z) for z in exterior_planes_nm)
                or exterior_planes_nm[0]>0
                or exterior_planes_nm[1]<sum(t["length_nm"] for t in parameters.get("layers",[]))):
            raise ValueError("supply exterior planes [left,right] in nm bracketing all finite sections")
        table["exterior_planes_nm"] = exterior_planes_nm
    facets = [0,sum(t["length_nm"] for t in parameters.get("layers",[]))]
    if parameters.get("radiation_load") is not None and exterior_leads and "right" in exterior_leads:
        raise ValueError("continuous right load replaces the exterior right lead")
    if parameters.get("left_load") is not None and exterior_leads and "left" in exterior_leads:
        raise ValueError("continuous left load replaces the exterior left lead")
    indices = {}
    if exterior_leads is not None:
        parameters,indices = _leads(parameters,exterior_planes_nm,exterior_leads)
        table.update(exterior_leads=exterior_leads,lead_material_indices={s:i+2 for s,i in indices.items()})
    observations = []
    if windows:
        table["windows"] = windows
        # Bare exterior guides are phase shifted for S. Propagate the entire
        # field (including decay) across that same distance for each window.
        planes = exterior_planes_nm or facets
        if not isinstance(windows,list):
            raise ValueError("supply a list of windows")
        for w in windows:
            if isinstance(w,dict) and "theta_rad" in w:
                observations.append(w)
                continue
            if not isinstance(w,dict) or w.get("side") not in ("left","right") or not (
                    type(w.get("distance_nm")) in (int,float) and w["distance_nm"]>=0):
                raise ValueError("require a side and nonnegative window distance")
            side = w["side"]
            i = int(side=="right")
            extra = 0 if side in indices else abs(planes[i]-facets[i])
            observations.append(dict(w,distance_nm=w["distance_nm"]+extra))
    if assignment_gap is not None:
        table["assignment_gap"] = assignment_gap
    if retain is not None:
        table["retain"] = retain
    if project_waves is not None:
        table["project_waves"] = project_waves
    for hz, wave, (local,evidence,issue) in zip(frequencies, waves, list(_materials(parameters,waves))):
        row = dict(frequency_Hz=hz, wavelength_nm=wave, S=None)
        samples.append(row)
        if not issue and any("photoelastic" in layer for layer in local.get("layers",[])):
            from .hybrid_mechanics import resolve
            local = resolve(local,wave,evidence)
            if local is None:
                issue = "outside photoelastic spectrum"
        if evidence:
            row["materials"] = evidence
        if issue:
            row.update(status="unavailable_material",reason=issue)
            continue
        if indices:
            layers = local["layers"]
            device = layers[:-len(indices)]
            ordered = ([layers[indices["left"]]] if "left" in indices else []) + device
            if "right" in indices:
                ordered.append(layers[indices["right"]])
            local = dict(local,layers=ordered)
        current = []
        try:
            traces = {} if subspaces is not None else None
            report = facet(**local, wavelength_nm=wave, _traces=current, windows=observations,
                           _trial_traces=traces)
        except (ValueError, np.linalg.LinAlgError) as exc:
            if not str(exc).startswith("unresolved") and not isinstance(exc, np.linalg.LinAlgError):
                raise
            row.update(status="unresolved", reason=str(exc))
            continue
        trial = report["fine"]
        row.update(status=report["status"], ports=trial["ports"], diagnostics=trial["diagnostics"])
        if report["status"] != "computed":
            if report["status"]=="unstable_port_count":
                row["trial_counts"] = {name:[sum(p["side"]==s for p in report[name]["ports"])
                                              for s in ("left","right")] for name in ("base","fine","wide")}
            continue
        planes = report["reference_planes_nm"]
        if exterior_planes_nm is not None:
            # A finite lead already reaches its plane. Shift only bare sides.
            ends = [exterior_planes_nm[i] if side in indices else facets[i]
                    for i,side in enumerate(("left","right"))]
            if indices:
                lead_loss = {s:trial["absorption"][0 if s=="left" else -1] for s in indices}
                lead_volumes = {}
                for side in indices:
                    volume = trial["volumes"][0 if side=="left" else -1]
                    if volume is not None:
                        volume["origin_nm"][2] = ends[0] if side=="left" else facets[1]
                        lead_volumes[side] = volume
                span = slice(int("left" in indices),-1 if "right" in indices else None)
                trial = dict(trial,absorption=trial["absorption"][span],volumes=trial["volumes"][span])
                offset = 0
                for volume,layer in zip(trial["volumes"],device):
                    if volume is not None:
                        volume["origin_nm"][2] = offset
                    offset += layer["length_nm"]
            trial,phase = _move_planes(trial,wave,ends,exterior_planes_nm)
            row.update(facet_planes_nm=facets,native_lead_phase=list(map(_pair_complex,phase)))
            planes = exterior_planes_nm
        signature = [d["multiplicities"] for d in trial["diagnostics"]]
        if subspaces is not None and retain is None:
            if not _compatible(subspaces,signature):
                row.update(status="incompatible_subspaces")
                continue
            row["refinement"] = _refinement(report,traces,subspaces,min_overlap)
            if any(info["status"]!="matched" for info in row["refinement"].values()):
                row.update(status="unresolved_refinement")
                continue
            signature = subspaces
        if project_waves is not None:
            anchor = hz==frequencies[0]
            if anchor:
                reference,groups = current,signature
            if reference is None:
                row.update(status="missing_reference")
                continue
            match = _project_waves(reference,current,groups,signature,project_waves,anchor)
            if isinstance(match,str):
                row.update(status=match)
                continue
            rotation,scores = match
            labels = [(side,i) for side in ("left","right") for i in range(len(project_waves[side]))]
            row.update(native_ports=trial["ports"],
                       ports=[dict(side=s,projected_wave=i) for s,i in labels],
                       other_guided=_residual_outputs(trial,rotation))
            table.update(channels=[f"{s}{i}" for s,i in labels],
                         reference_planes_nm=[planes[int(s=="right")] for s,_ in labels])
        elif retain is not None:
            if _cold is not None:
                anchor = anchors[hz]
                if anchor["status"]!="solved":
                    row.update(status="missing_cold_reference")
                    continue
                values = np.asarray(anchor["aligned_H"])
                if np.any(values[:,:,1]):
                    raise ValueError("require real retained cold traces")
                reference,groups = values[:,:,0],blocks
                row["cold_aligned_H"] = anchor["aligned_H"]
            elif hz==frequencies[0]:
                if subspaces is not None and not _compatible(subspaces,signature):
                    row.update(status="incompatible_subspaces")
                    continue
                reference,groups = current,subspaces or signature
            if reference is None:
                row.update(status="missing_reference")
                continue
            match = _retain(reference,current,groups,signature,retain,min_overlap,subspaces is not None)
            if isinstance(match,str):
                row.update(status=match)
                if hz==frequencies[0]:
                    reference = None
                continue
            rotation,scores,order = match
            row.update(native_order=order,native_ports=trial["ports"],
                       ports=[trial["ports"][i] for i in order],
                       other_guided=_other_outputs(trial,rotation,order))
            table.update(channels=[f"{s}{i}" for s,n in zip(("left","right"),retain) for i in range(n)],
                         reference_planes_nm=[z for z,n in zip(planes,retain)
                                              for _ in range(n)])
        elif hz == frequencies[0]:
            reference = current
            groups = signature
            sides = [p["side"] for p in trial["ports"]]
            table.update(channels=[f"{s}{i}" for s in ("left","right") for i in range(sides.count(s))],
                         reference_planes_nm=[planes[int(s=="right")] for s in sides])
            rotation, scores = np.eye(len(current)), [1.0]*len(sum(groups, []))
        elif (reference is not None and assignment_gap is not None
              and list(map(sum,signature))==list(map(sum,groups))):
            rotation,scores,order,gap = _assign(reference,current,signature)
            row.update(assignment_margin=gap,native_ports=trial["ports"],native_order=order)
            if gap is not None and gap<assignment_gap:
                row.update(status="ambiguous_assignment")
                continue
            row["ports"] = [trial["ports"][i] for i in order]
        elif reference is None or signature != groups:
            row.update(status="missing_reference" if reference is None else "changed_subspace")
            continue
        else:
            rotation, scores = _align(reference, current, sum(groups, []))
        if subspaces is not None:
            active = subspaces
            if retain is not None:
                active = [[w for w,end in zip(blocks,np.cumsum(blocks)) if end<=count]
                          for count,blocks in zip(retain,subspaces)]
                row["native_port_counts"] = list(map(sum,signature))
                row["anchor_port_counts"] = list(map(sum,groups))
            indices_eff = np.array([port["n_eff"] for port in trial["ports"]])
            row.update(native_ports=trial["ports"],
                       n_eff_matrix=(rotation.T @ (indices_eff[:,None]*rotation)).tolist(),
                       ports=[dict(side=side,subspace=j,component=i)
                              for side,blocks in zip(("left","right"),active)
                              for j,width in enumerate(blocks) for i in range(width)])
        row["min_cosines"] = scores
        if np.iscomplexobj(rotation):
            row.update(local_from_reference=[list(map(_pair_complex,r)) for r in rotation],
                       local_from_reference_format="real_imag_pairs")
        else:
            row["local_from_reference"] = rotation.tolist()
        if min(scores) < min_overlap:
            row.update(status="weak_overlap")
            continue
        if save_traces:
            aligned = np.column_stack(current) @ rotation
            if retain is not None:
                row["native_H"] = [list(map(_pair_complex,v)) for v in current]
            row["aligned_H"] = [list(map(_pair_complex,v)) for v in aligned.T]
        # Radiation and Joule forms live at the facets and depend only on
        # the launch path. S already includes both paths at this point.
        launch = rotation if exterior_planes_nm is None else phase[:,None]*rotation
        if "gap_ports" in trial:
            row["gap_ports"] = {}
            for name,matrix in trial["gap_ports"].items():
                transfer = np.array([[complex(*z) for z in r] for r in matrix]) @ launch
                row["gap_ports"][name] = [list(map(_pair_complex,r)) for r in transfer]
        row.update(status="solved", channels=table["channels"], power_unit="W",
                   reference_planes_nm=table["reference_planes_nm"], S=_rotate(trial["S"], rotation),
                   radiation={k:_rotate(g,launch) for k,g in trial["radiation"].items()},
                   absorption=[_rotate(g,launch) for g in trial["absorption"]])
        if windows:
            row["windows"] = {
                w["id"]:dict(spec=w,forms={k:_rotate(g,launch) for k,g in
                                          trial["windows"][w["id"]]["forms"].items()})
                for w in windows}
        def rotate_volume(volume):
            return dict(volume,absorption=[_rotate(g,launch) for g in volume["absorption"]],
                        outside=_rotate(volume["outside"],launch))
        if indices:
            row["lead_absorption"] = {s:_rotate(g,launch) for s,g in lead_loss.items()}
            if lead_volumes:
                row["lead_volumes"] = {s:rotate_volume(v) for s,v in lead_volumes.items()}
        if "volumes" in trial:
            row["volumes"] = [None if v is None else rotate_volume(v) for v in trial["volumes"]]
        matrix = np.array(trial["S"])
        row["passive"] = bool(np.linalg.norm(matrix[:,:,0]+1j*matrix[:,:,1], 2) <= 1+1e-7)
    count = sum(r["status"] == "solved" for r in samples)
    return dict(status="solved" if count == len(samples) else "partial" if count else "unresolved",
                solved=count, samples=samples, uncovered=[], phase="exp(-iwt)", power_unit="W",
                basis="orthogonal_power_waves", tables=[table], reference_Hz=frequencies[0],
                min_overlap=min_overlap)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
