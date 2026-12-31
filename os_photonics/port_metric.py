"""Convert full-rank modal coordinates to standalone orthogonal power waves."""
import json
import sys

from .port_receiver import _frequency, _number, _vector

try:
    import numpy as np
except ImportError:
    np = None


def _pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def _matrix(rows, n):
    if not isinstance(rows, list) or len(rows) != n:
        raise ValueError("require a square complex matrix")
    return np.asarray([_vector(r, n) for r in rows])


def _factor(rows, planes):
    """Ordered power coordinates w = R c, G = R* R with positive diagonal."""
    g = _matrix(rows, len(planes))
    if any(g[i, j] and a != b for i, a in enumerate(planes) for j, b in enumerate(planes)):
        raise ValueError("no power overlap between distinct planes")
    scale = np.max(abs(g))
    if not np.max(abs(g - g.conj().T)) <= 1e-12 * scale:
        raise ValueError("require Hermitian power metrics")
    try:
        r = np.linalg.cholesky((g + g.conj().T) / 2).conj().T
    except np.linalg.LinAlgError as exc:
        raise ValueError("require positive definite power metrics") from exc
    return r, float(np.linalg.cond(r))


def _validate(source,channels,reference_planes_nm,phase,power_unit,samples,max_condition,gain_tolerance):
    if (not isinstance(source, str) or not source.strip() or not isinstance(channels, list)
            or not channels or not all(isinstance(c, str) and c.strip() for c in channels)
            or len(set(channels)) != len(channels) or not isinstance(reference_planes_nm, list)
            or len(reference_planes_nm) != len(channels) or not all(map(_number, reference_planes_nm))
            or phase != "exp(-iwt)" or power_unit not in ("W", "W/m")
            or not isinstance(samples, list) or not samples
            or not _number(max_condition) or max_condition < 1
            or not _number(gain_tolerance) or gain_tolerance < 0):
        raise ValueError("require sourced channels, planes, phase, units, samples and limits")


def _flux(sample,channels,planes):
    n = len(channels)
    if set(sample) != {"frequency_Hz", "S", "faces"} or not sample["faces"]:
        raise ValueError("supply frequency_Hz, coefficient S and sampled faces")
    flux = np.zeros((2*n, 2*n), complex)
    seen = set()
    for face in sample["faces"]:
        labels = face["channels"]
        areas = face["area_m2"]
        if (not isinstance(labels, list) or not labels or len(set(labels)) != len(labels)
                or seen.intersection(labels) or not isinstance(areas, list) or not areas
                or any(not _number(v) or v <= 0 for v in areas)):
            raise ValueError("supply distinct face channels and positive areas")
        seen.update(labels)
        ids = [channels.index(k) for k in labels]
        if len({planes[i] for i in ids}) != 1:
            raise ValueError("one reference plane per face")
        ids += [i+n for i in ids]
        traces = []
        for name in ("incident", "outgoing"):
            v = np.asarray(face[name])
            if (v.shape != (len(labels), len(areas), 4, 2) or v.dtype.kind not in "iuf"
                    or not np.isfinite(v).all()):
                raise ValueError("supply finite [Ex,Ey,Hx,Hy] pairs per channel and point")
            traces.append(v[..., 0] + 1j*v[..., 1])
        ex, ey, hx, hy = np.concatenate(traces).transpose(2, 0, 1)
        power = ((hy.conj()*areas) @ ex.T - (hx.conj()*areas) @ ey.T)/2
        flux[np.ix_(ids,ids)] = (power + power.conj().T)/2
    if seen != set(channels):
        raise ValueError("cover each channel once")
    return flux


def _signature(sample,channels,flux,row):
    n = len(channels)
    transform = np.zeros_like(flux)
    for face in sample["faces"]:
        ids = [channels.index(c) for c in face["channels"]]
        m = len(ids)
        idx = np.ix_(ids+[i+n for i in ids],ids+[i+n for i in ids])
        values,vectors = np.linalg.eigh(flux[idx])
        row["spectra"].append(dict(channels=face["channels"],values=values.tolist()))
        if not values[m-1]<0<values[m]:
            return None
        transform[idx] = np.sqrt(abs(values))[:,None]*vectors.conj().T
    return transform


def signed(*, samples, source, channels, reference_planes_nm, phase, power_unit,
           max_condition, gain_tolerance):
    """Factor full outward flux by face, including incident/outgoing interference."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    request = dict(source=source,channels=channels,reference_planes_nm=reference_planes_nm,
                   phase=phase,power_unit=power_unit,max_condition=max_condition,
                   gain_tolerance=gain_tolerance)
    _validate(samples=samples,**request)
    if power_unit!="W":
        raise ValueError("sampled face fields require watts")
    n = len(channels)
    labels = ["signed:"+c for c in channels]
    rows = []
    solved = 0
    seen = set()
    for sample in samples:
        f = _frequency(sample["frequency_Hz"])
        if f in seen:
            raise ValueError("duplicate frequency")
        seen.add(f)
        s = _matrix(sample["S"],n)
        flux = _flux(sample,channels,reference_planes_nm)
        row = dict(frequency_Hz=str(f),native=sample,channels=labels,
                   reference_planes_nm=reference_planes_nm,power_unit="W",S=None,
                   flux_gram=_pairs(flux),spectra=[])
        rows.append(row)
        transform = _signature(sample,channels,flux,row)
        if transform is None:
            row.update(status="unbalanced_signature")
        if "status" in row:
            continue
        # Project the native scattering graph [I; S] into both signed subspaces.
        incident,outgoing = np.split(transform[:,:n]+transform[:,n:]@s,2)
        scale = np.linalg.norm(transform,2)
        weakest = np.linalg.svd(incident,compute_uv=False)[-1]
        if (np.linalg.cond(transform)>max_condition or weakest<scale/max_condition
                or np.linalg.cond(incident)>max_condition):
            row.update(status="ill_conditioned")
            continue
        normalized = np.linalg.solve(incident.T,outgoing.T).T
        gain = float(np.linalg.norm(normalized,2))**2
        row.update(status="solved",S=_pairs(normalized),max_power_gain=gain,
                   passive=gain<=1+gain_tolerance,joint_to_power=_pairs(transform),
                   incident_to_power=_pairs(incident))
        solved += 1
    return dict(status="solved" if solved==len(rows) else "partial" if solved else "unresolved",
                samples=rows,solved=solved,native_channels=channels,channels=labels,source=source,
                reference_planes_nm=reference_planes_nm,power_unit=power_unit,phase=phase,
                basis="orthogonal_power_waves",uncovered=[],max_condition=max_condition,
                gain_tolerance=gain_tolerance)


def solve(*, source, channels, reference_planes_nm, phase, power_unit, samples,
          max_condition, gain_tolerance):
    """Import coefficient scattering matrices with independent input/output Grams."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    _validate(source,channels,reference_planes_nm,phase,power_unit,samples,max_condition,gain_tolerance)
    names = ["power:" + c for c in channels]
    result = []
    seen = set()
    solved = 0
    for sample in samples:
        if set(sample) != {"frequency_Hz", "incident_gram", "outgoing_gram", "S"}:
            raise ValueError("supply frequency_Hz, incident_gram, outgoing_gram and S")
        f = _frequency(sample["frequency_Hz"])
        if f in seen:
            raise ValueError("duplicate frequency")
        seen.add(f)
        row = dict(frequency_Hz=str(f), native=sample, channels=names,
                   reference_planes_nm=reference_planes_nm, power_unit=power_unit, S=None)
        result.append(row)
        s = _matrix(sample["S"], len(channels))
        a, ca = _factor(sample["incident_gram"], reference_planes_nm)
        b, cb = _factor(sample["outgoing_gram"], reference_planes_nm)
        row.update(incident_condition=ca, outgoing_condition=cb)
        if max(ca, cb) > max_condition:
            row.update(status="ill_conditioned")
            continue
        # S maps coordinates, unlike a quadratic loss form.
        normalized = np.linalg.solve(a.T, (b @ s).T).T
        gain = float(np.linalg.norm(normalized, 2)) ** 2
        row.update(status="solved", S=_pairs(normalized), max_power_gain=gain,
                   passive=gain <= 1 + gain_tolerance,
                   incident_to_power=_pairs(a), outgoing_to_power=_pairs(b))
        solved += 1
    return dict(status="solved" if solved == len(samples) else "partial" if solved else "unresolved",
                solved=solved, source=source, native_channels=channels, channels=names,
                reference_planes_nm=reference_planes_nm, samples=result, uncovered=[],
                basis="orthogonal_power_waves", phase=phase, power_unit=power_unit,
                max_condition=max_condition, gain_tolerance=gain_tolerance)


def from_fields(*, samples, cross_tolerance, **request):
    """Integrate outward time-average Poynting flux on port faces in SI units."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (request["power_unit"] != "W" or not _number(cross_tolerance)
            or cross_tolerance < 0 or not isinstance(samples, list) or not samples):
        raise ValueError("require W, field samples and a nonnegative cross tolerance")
    channels = request["channels"]
    n = len(channels)
    tables, checks = [], []
    for sample in samples:
        flux = _flux(sample,channels,request["reference_planes_nm"])
        tables.append(dict(frequency_Hz=sample["frequency_Hz"], S=sample["S"],
                           incident_gram=_pairs(-flux[:n,:n]), outgoing_gram=_pairs(flux[n:,n:])))
        checks.append(flux[:n,n:])
    report = solve(samples=tables, **request)
    for row, cross, sample in zip(report["samples"], checks, samples):
        row.update(faces=sample["faces"], cross_gram=_pairs(cross))
        if row["status"] != "solved":
            continue
        a = _matrix(row["incident_to_power"], n)
        b = _matrix(row["outgoing_to_power"], n)
        left = np.linalg.solve(a.conj().T, cross)
        bound = float(np.linalg.norm(np.linalg.solve(b.T, left.T).T, 2))
        row["relative_cross_bound"] = bound
        if bound > cross_tolerance:
            row.update(status="coupled_flux", S=None)
            for key in ("passive", "max_power_gain"):
                del row[key]
            report["solved"] -= 1
            report["status"] = "partial" if report["solved"] else "unresolved"
    return dict(report, cross_tolerance=cross_tolerance)


def _cell_sample(sample):
    faces = []
    for face in sample["faces"]:
        if "uv_m" in face or "area_m2" in face:
            raise ValueError("supply grid edges only for rectangular cell traces")
        u,v = face["edges_m"]
        for axis in (u,v):
            if (len(axis)<2 or not all(map(_number,axis))
                    or any(a>=b for a,b in zip(axis,axis[1:]))):
                raise ValueError("strictly increasing local grid edges required")
        area = np.outer(np.diff(v),np.diff(u))
        faces.append(dict(face,area_m2=area.ravel().tolist(),
                          uv_m=[[x,y] for y in v[:-1] for x in u[:-1]]))
    return dict(sample,faces=faces)


def _intersection(a,b):
    # Isometric embedding of both piecewise constant traces on their
    # common refinement. Inputs already include sqrt(area) per row.
    axes = []
    for first,second in zip(a,b):
        if first[0]!=second[0] or first[-1]!=second[-1]:
            raise ValueError("rectangular face domains must coincide")
        axes.append(np.union1d(first,second))

    def embed(power,grid):
        u,v = grid
        x,y = axes
        i = np.searchsorted(u,x[:-1],side="right")-1
        j = np.searchsorted(v,y[:-1],side="right")-1
        ratio = np.outer(np.diff(y)/np.diff(v)[j],np.diff(x)/np.diff(u)[i])
        index = j[:,None]*(len(u)-1)+i
        values = power.reshape(-1,4,power.shape[1])[index]
        return (values*np.sqrt(ratio)[...,None,None]).reshape(-1,power.shape[1])
    return embed, (len(axes[0])-1)*(len(axes[1])-1)


def _reference(anchor,request,cell_grids,signed_flux):
    if (set(anchor)!={"source","faces","frequency_Hz"} or
            not isinstance(anchor["source"],str) or not anchor["source"].strip()):
        raise ValueError("supply independent anchor source, frequency_Hz and faces")
    # Use the field-only metric of the reference. The zero placeholder
    # never enters an exported or tracked scattering matrix.
    n = len(request["channels"])
    sample = dict(frequency_Hz=anchor["frequency_Hz"],faces=anchor["faces"],
                  S=_pairs(np.zeros((n,n),complex)))
    if cell_grids:
        sample = _cell_sample(sample)
    if signed_flux:
        flux = _flux(sample,request["channels"],request["reference_planes_nm"])
        row = dict(frequency_Hz=sample["frequency_Hz"],faces=sample["faces"],spectra=[])
        joint = _signature(sample,request["channels"],flux,row)
        if joint is None or np.linalg.cond(joint)>request["max_condition"]:
            raise ValueError("unresolved signed anchor flux")
        row["joint_to_power"] = _pairs(joint)
        return row
    report = from_fields(samples=[sample],**request)
    if report["status"]!="solved":
        raise ValueError("unresolved anchor flux")
    return report["samples"][0]


def checkpoint(report):
    """Retain only the last good endpoint of a completed chunk for monotone continuation."""
    row = report["samples"][-1]
    if row["status"]!="solved":
        raise ValueError("cannot resume across a tracking gap without a new anchor")
    fields = ("joint_to_power",) if "joint_to_power" in row else ("incident_to_power","outgoing_to_power")
    return dict(metadata={k:report[k] for k in _TRACK_KEYS},
                endpoint={k:row[k] for k in ("frequency_Hz","faces",*fields)})


_TRACK_KEYS = ("source","native_channels","reference_planes_nm","phase","power_unit",
               "impedance_ohm","min_overlap","max_relative_error","cross_tolerance",
               "max_condition","gain_tolerance","cell_grids","origin_Hz","anchor_source")


def track(*, samples, impedance_ohm, max_relative_error, min_overlap, cell_grids=False,
          anchor=None, resume=None, signed_flux=False, **request):
    """Register samples on common face grids and transport power bases in frequency order."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not _number(impedance_ohm) or impedance_ohm<=0 or not _number(max_relative_error)
            or max_relative_error<0 or not _number(min_overlap) or not 0<min_overlap<=1):
        raise ValueError("give a positive E/H scale, residual limit and minimum overlap in (0,1]")
    if cell_grids:
        samples = [_cell_sample(s) for s in samples]
    if type(signed_flux) is not bool:
        raise ValueError("signed_flux must be boolean")
    if signed_flux:
        if "cross_tolerance" in request:
            raise ValueError("omit cross_tolerance for joint signed tracking")
        report = signed(samples=samples,**request)
        report.update(cross_tolerance=None,signed_flux=True)
        for row in report["samples"]:
            row["faces"] = row["native"]["faces"]
    else:
        report = from_fields(samples=samples,**request)
    report["samples"].sort(key=lambda r:_frequency(r["frequency_Hz"]))
    n = len(report["channels"])
    common = [("tracked_signed:" if signed_flux else "tracked:")+c for c in request["channels"]]
    report.update(channels=common,impedance_ohm=impedance_ohm,min_overlap=min_overlap,
                  max_relative_error=max_relative_error,solved=0)
    grids = None
    previous = {}
    stopped = False
    first = report["samples"][0]["frequency_Hz"]
    report.update(cell_grids=cell_grids,origin_Hz=first,anchor_source=None)
    start = None
    if anchor is not None:
        if resume is not None or _frequency(anchor["frequency_Hz"])!=_frequency(first):
            raise ValueError("anchor only at first frequency of a fresh segment")
        start = _reference(anchor,request,cell_grids,signed_flux)
        report["anchor_source"] = anchor["source"]
        report["anchor"] = anchor
    if resume is not None:
        meta = resume["metadata"]
        report.update(origin_Hz=meta["origin_Hz"],anchor_source=meta["anchor_source"])
        if meta!={k:report[k] for k in _TRACK_KEYS}:
            raise ValueError("checkpoint requires identical port and tracking settings")
        start = resume["endpoint"]
        if _frequency(start["frequency_Hz"])>=_frequency(first):
            raise ValueError("resume strictly above the previous frequency")
        report["resumed_after_Hz"] = start["frequency_Hz"]
    for row in ([dict(start,status="solved")] if start is not None else [])+report["samples"]:
        seed = start is not None and grids is None
        registered = {}
        for face in row["faces"]:
            ids = [request["channels"].index(c) for c in face["channels"]]
            points = face["uv_m"]
            if (len(points)!=len(face["area_m2"]) or any(len(p)!=2 or not all(map(_number,p)) for p in points)
                    or len(set(map(tuple,points)))!=len(points)):
                raise ValueError("give distinct local u,v coordinates in metres per face point")
            order = (list(range(len(points))) if cell_grids else
                     sorted(range(len(points)),key=lambda i:tuple(points[i])))
            key = tuple(sorted(ids))
            registered[key] = (face,ids,order,[(tuple(points[i]),face["area_m2"][i]) for i in order])
        grid = {key:data[-1] for key,data in registered.items()}
        if grids is not None and (grid.keys()!=grids.keys() or not cell_grids and grid!=grids):
            raise ValueError("match face channel sets, coordinates and areas at every frequency")
        grids = grid
        row["channels"] = common
        if row["status"]!="solved":
            stopped = True
            continue
        if stopped:
            row.update(status="tracking_gap",S=None)
            continue
        maps = {}
        row["registration"] = []
        if signed_flux:
            joint = _matrix(row["joint_to_power"],2*n)
            inverse = np.linalg.solve(joint,np.eye(2*n))
        for direction in ("incident","outgoing"):
            if not signed_flux:
                factor = _matrix(row[direction+"_to_power"],n)
            rotation = np.eye(n,dtype=complex)
            for key,(face,ids,order,_) in registered.items():
                idx = np.ix_(key,key)
                def trace(name):
                    raw = np.asarray(face[name])[:,order]
                    fields = (raw[...,0]+1j*raw[...,1])*[1,1,impedance_ohm,impedance_ohm]
                    fields *= np.sqrt(np.array(face["area_m2"])[order])[None,:,None]
                    return fields[np.argsort(ids)].reshape(len(key),-1).T
                if signed_flux:
                    # A unit signed wave generally contains BOTH native directions.
                    both = key+tuple(i+n for i in key)
                    cols = key if direction=="incident" else both[len(key):]
                    basis = np.hstack([trace("incident"),trace("outgoing")])
                    power = basis@inverse[np.ix_(both,cols)]
                else:
                    power = np.linalg.solve(factor[idx].T,trace(direction).T).T
                old = previous.get((direction,key))
                if old is not None:
                    reference,old_grid = old
                    target = power
                    extra = {}
                    if cell_grids:
                        embed,count = _intersection(face["edges_m"],old_grid)
                        target = embed(power,face["edges_m"])
                        reference = embed(reference,old_grid)
                        extra["intersection_cells"] = count
                    # Closest unitary on this face only. Principal cosines
                    # separately test loss of subspace at a frequency step.
                    left,_,right = np.linalg.svd(target.conj().T@reference)
                    rotation[idx] = left@right
                    qa,qb = np.linalg.qr(target)[0],np.linalg.qr(reference)[0]
                    overlap = float(np.linalg.svd(qa.conj().T@qb,compute_uv=False)[-1])
                    error = float(np.linalg.norm(target@rotation[idx]-reference)/np.linalg.norm(reference))
                    row["registration"].append(dict(direction=direction,channels=[common[i] for i in key],
                                                     minimum_cosine=overlap,relative_error=error,**extra))
                    if overlap<min_overlap or error>max_relative_error:
                        stopped = True
                previous[direction,key] = power@rotation[idx],face.get("edges_m")
            maps[direction] = rotation
            if not signed_flux:
                row[direction+"_to_power"] = _pairs(rotation.conj().T@factor)
            row[direction+"_rotation"] = _pairs(rotation)
        if seed:
            continue
        if stopped:
            row.update(status="tracking_mismatch",S=None)
        else:
            row["S"] = _pairs(maps["outgoing"].conj().T@_matrix(row["S"],n)@maps["incident"])
            if signed_flux:
                a,b = maps["incident"].conj().T,maps["outgoing"].conj().T
                row["joint_to_power"] = _pairs(np.vstack((a@joint[:n],b@joint[n:])))
                row["incident_to_power"] = _pairs(a@_matrix(row["incident_to_power"],n))
            report["solved"] += 1
    count = report["solved"]
    report["status"] = "solved" if count==len(samples) else "partial" if count else "unresolved"
    return report


def ensemble(*, scenarios, **request):
    """Transport complete, correlated anchor and field realizations without dropping gaps."""
    if not scenarios:
        raise ValueError("supply joint calibration scenarios")
    rows = []
    seen = set()
    for case in scenarios:
        if (set(case)!={"id","weight","anchor","samples"} or not isinstance(case["id"],str)
                or not case["id"].strip() or case["id"] in seen
                or not _number(case["weight"]) or case["weight"]<=0 or case["anchor"] is None):
            raise ValueError("require distinct named positive weights, anchors and samples")
        seen.add(case["id"])
        report = track(anchor=case["anchor"],samples=case["samples"],**request)
        if report["status"]=="missing_dependency":
            return report
        rows.append(dict(id=case["id"],weight=case["weight"],report=report))
    return dict(status="solved" if all(r["report"]["status"]=="solved" for r in rows)
                else "unresolved",scenarios=rows)


def apply(*, report, lines):
    """Drive exact sampled frequencies in native coefficients, retaining interference."""
    from .port_receiver import solve as receive
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    n = len(report["channels"])
    rows = {_frequency(r["frequency_Hz"]): r for r in report["samples"]}
    drives = []
    for line in lines:
        row = rows.get(_frequency(line["frequency_Hz"]))
        if row is None or row["status"] != "solved":
            raise ValueError("native drive needs resolved power coordinates at every frequency")
        a = _matrix(row["incident_to_power"], n) @ _vector(line["incident"], n)
        drives.append(dict(frequency_Hz=row["frequency_Hz"], incident=_pairs(a)))
    output = receive(report=report, lines=drives, **{k: report[k] for k in
                     ("source", "channels", "reference_planes_nm", "phase", "power_unit")})
    for line, native in zip(output["lines"], lines):
        row = rows[_frequency(line["frequency_Hz"])]
        if "joint_to_power" in row:
            b = _matrix(row["native"]["S"],n)@_vector(native["incident"],n)
        else:
            b = np.linalg.solve(_matrix(row["outgoing_to_power"], n), _vector(line["outgoing"], n))
        line.update(native_outgoing=_pairs(b), native_incident=native["incident"])
    return dict(output, native_channels=report["native_channels"])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--signed", action="store_true")
    mode.add_argument("--ensemble", action="store_true")
    mode.add_argument("--track", action="store_true", help="transport power coordinates across frequencies")
    mode.add_argument("--fields", action="store_true", help="integrate sampled face fields")
    args = parser.parse_args()
    handler = signed if args.signed else ensemble if args.ensemble else track if args.track else from_fields if args.fields else solve
    print(json.dumps(handler(**json.load(sys.stdin)), allow_nan=False))
