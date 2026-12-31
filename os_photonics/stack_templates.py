"""Bounded overlap of tiled receivers and trusted external binary ports."""
from contextlib import ExitStack
from hashlib import sha256
from itertools import islice


def _axis(ports, region, pitch, axis):
    """Merge regular edges lazily. Compare actual edges even at almost coincident cuts."""
    start = region["first"][axis]
    end = start+region["shape"][axis]
    x = pitch*start
    grids = [(p["lower_nm"][axis],p["pitch_nm"][axis],p["shape"][axis])
             for p in ports.values()]
    grids.append((pitch*start,pitch,end-start))
    indices = []
    def edge(j,i):
        return pitch*(start+i) if j==len(ports) else grids[j][0]+i*grids[j][1]
    for j,(lo,step,n) in enumerate(grids):
        if lo>x or edge(j,n)<pitch*end:
            raise ValueError("external grid does not cover receiver")
        left,right = 0,n
        while right-left>1:
            mid = (left+right)//2
            if edge(j,mid)<=x:
                left = mid
            else:
                right = mid
        indices.append(left)
    while x<pitch*end:
        edges = [edge(j,i+1) for j,i in enumerate(indices)]
        stop = min(edges)
        if not stop>x:
            raise ValueError("unresolved template spacing")
        yield (stop-x)/pitch,tuple(indices)
        indices = [i+int(e==stop) for i,e in zip(indices,edges)]
        x = stop


def _strips(files, ports, region, pitch, fields, width, weights=None):
    import numpy as np
    from .yee_modes import _complex
    from .yee_current import _pairs
    camera = [np.stack([_complex(fields[label][k]) for k in ("E_V_s_m","H_A_s_m")])
              for label in ("signal","reference")] if fields is not None else []
    for dx,ix in _axis(ports,region,pitch,0):
        rows = _axis(ports,region,pitch,1)
        while True:
            part = list(islice(rows,width))
            if not part:
                break
            dy,iy = zip(*part)
            scale = np.sqrt(dx*np.asarray(dy))
            columns = []
            for j,(name,p) in enumerate(ports.items()):
                y = np.array([k[j] for k in iy])
                f = files[name]
                f.seek(64*(ix[j]*p["shape"][1]+int(y[0])))
                data = np.fromfile(f,dtype="<c16",count=4*int(y[-1]-y[0]+1))
                values = data.reshape(-1,2,2)[y-y[0]].transpose(1,2,0)
                columns.append(values*np.exp(1j*p["phase_rad"]))
            if fields is None:
                data = np.array(columns)*scale
                if not np.isfinite(data).all():
                    raise ValueError("nonfinite external field")
                yield data
                continue
            if weights is not None:
                lookup = dict(zip(ports, columns))
                columns = [sum(w*lookup[k] for k,w in terms.items()) for terms in weights.values()]
            columns.extend(f[:,:,ix[-1],:][:,:,[k[-1] for k in iy]] for f in camera)
            yield [dict(E_V_s_m=_pairs(e*scale),H_A_s_m=_pairs(h*scale)) for e,h in columns]


def project(directory, *, files, ports, line, plane, mixture, strip_cells=512, rtol=1e-10):
    """files maps each port name to its raw x,y,E/H,x/y complex128 file."""
    data = spectrum(directory, files=files, ports=ports, lines=[line], plane=plane,
                    mixture=mixture, modes={k:[k] for k in ports}, strip_cells=strip_cells, rtol=rtol)
    result, = data["results"]
    del result["weights"], result["wavelength_nm"]
    return dict(result, ports=ports)


def _weights(ports, keys, wave):
    """Linear interpolation of phase-registered fields in optical frequency."""
    if not keys or not isinstance(keys, list):
        raise ValueError("list at least one sample per mode")
    samples = sorted((ports[k]["wavelength_nm"],k) for k in keys)
    if len(set(w for w,k in samples)) != len(samples):
        raise ValueError("duplicate mode wavelengths")
    for w,k in samples:
        if w == wave:
            return {k:1.}
    for (a,k),(b,l) in zip(samples,samples[1:]):
        if a < wave < b:
            u = ((wave-a)/(b-a))*(b/wave)
            return {k:1-u,l:u}
    raise ValueError("cannot extrapolate spectral templates")


def _clusters(ports, modes, tolerance):
    """Union close training pairs and sampled order reversals, never held modes."""
    from itertools import combinations
    from .finite_aperture import _number
    if not _number(tolerance) or tolerance<0:
        raise ValueError("use a nonnegative effective-index tolerance")
    values = {}
    axis = None
    for name,keys in modes.items():
        ordered = sorted(keys,key=lambda k:ports[k]["wavelength_nm"])
        waves = [ports[k]["wavelength_nm"] for k in ordered]
        column = [ports[k].get("n_eff") for k in ordered]
        if (len(set(waves))!=len(waves) or len(waves)<2 or
                (axis is not None and waves!=axis) or not all(map(_number,column))):
            raise ValueError("use real n_eff at distinct common training wavelengths")
        axis = waves
        values[name] = column
    labels = {name:i for i,name in enumerate(modes)}
    edges = []
    for a,b in combinations(modes,2):
        gaps = [x-y for x,y in zip(values[a],values[b])]
        close = [w for w,d in zip(axis,gaps) if abs(d)<=tolerance]
        reversals = [[w,v] for w,v,d,e in zip(axis,axis[1:],gaps,gaps[1:])
                     if d<0<e or e<0<d]
        if close or reversals:
            edges.append(dict(pair=[a,b],close_nm=close,reversals_nm=reversals))
            left,right = labels[a],labels[b]
            for k in labels:
                if labels[k]==right:
                    labels[k] = left
    groups = {}
    for name,label in labels.items():
        groups.setdefault(label,[]).append(name)
    return list(groups.values()), edges


def spectrum(directory, *, files, ports, lines, plane, mixture, modes, strip_cells=512, rtol=1e-10, holdouts=(),
             min_overlap=None, exposure=None, subspaces=None, neff_gap=None):
    """Verify every source once, then project one line at a time on local common refinements."""
    from .stack_store import _open, _check, _pair, _numbers, stream, _compress
    _,job,key = _open(directory)
    if (not modes or not lines or not isinstance(lines,list) or len(set(lines)) != len(lines)
            or any(not isinstance(v,list) for v in modes.values())):
        raise ValueError("supply distinct lines and group all samples by mode")
    for line in lines:
        _check(job,line)
    training = {k for group in modes.values() for k in group}
    held = {}
    samples = set(training)
    for row in holdouts:
        line, ids = row["line"], row["samples"]
        _check(job,line)
        if (line not in lines or line in held or ids.keys()!=modes.keys()
                or samples.intersection(ids.values()) or len(set(ids.values()))!=len(ids)
                or any(ports[k]["wavelength_nm"]!=job["wavelengths_nm"][line] for k in ids.values())):
            raise ValueError("use distinct held samples at the requested line for every mode")
        samples.update(ids.values())
        held[line] = ids
    if samples != set(ports):
        raise ValueError("group all template samples")
    if (not ports or files.keys()!=ports.keys() or type(strip_cells)!=int or strip_cells<=0
            or type(plane)!=int or not 0<=plane<len(job["planes"])):
        raise ValueError("expected matching external files, a plane and positive strip_cells")
    with ExitStack() as stack:
        opened = {}
        for name,p in ports.items():
            m,n = _pair(p["shape"],True)
            if (not _numbers([p["wavelength_nm"]]) or p["wavelength_nm"]<=0
                    or p["index"]!=job["planes"][plane]["index"] or p["basis"]!=["x","y"]
                    or p["phase"]!="exp(-iwt)" or not p["source"].strip()
                    or len(p["lower_nm"])!=2 or len(p["pitch_nm"])!=2
                    or not _numbers([*p["lower_nm"],*p["pitch_nm"],p["phase_rad"]])
                    or min(p["pitch_nm"])<=0):
                raise ValueError("register the source, plane, frequency, grid, phase and axes")
            f = opened[name] = stack.enter_context(open(files[name],"rb"))
            digest = sha256()
            for block in iter(lambda:f.read(1<<20),b""):
                digest.update(block)
            if f.tell()!=64*m*n or digest.hexdigest()!=p["sha256"]:
                raise ValueError(f"template size or digest mismatch for {name}")
        output = dict(ports=ports,modes=modes)
        if neff_gap is not None:
            if subspaces is not None:
                raise ValueError("choose explicit groups or neff_gap")
            subspaces,edges = _clusters(ports,modes,neff_gap)
            output.update(neff_gap=neff_gap,group_edges=edges)
        if subspaces is not None:
            maps, trace = _subspaces(opened,{k:ports[k] for k in training},modes,
                job["planes"][plane],job["pitch_nm"],strip_cells,min_overlap,subspaces,rtol)
            output.update(subspaces=trace,min_overlap=min_overlap)
        elif min_overlap is not None:
            aligned, transport = _align(opened,{k:ports[k] for k in training},modes,
                                        job["planes"][plane],job["pitch_nm"],strip_cells,min_overlap)
            ports = {**ports, **aligned}
            output.update(transport=transport,min_overlap=min_overlap)

        def evaluate(line, weights):
            used = {k:ports[k] for terms in weights.values() for k in terms}

            def blocks():
                for region,(fields,) in stream(directory,lines=[line],plane=plane):
                    yield from _strips(opened,used,region,job["pitch_nm"],fields[mixture],
                                       strip_cells,weights)
            return _compress(blocks(),list(modes),job,rtol)

        results = []
        for line in lines:
            wave = job["wavelengths_nm"][line]
            weights = {name:_weights(ports,keys,wave) for name,keys in modes.items()}
            if subspaces is not None:
                weights = {name:{i:w*z for k,w in terms.items() for i,z in maps[k].items()}
                           for name,terms in weights.items()}
            result = dict(evaluate(line,weights),key=key,line=line,plane=plane,mixture=mixture,
                          strip_cells=strip_cells,wavelength_nm=wave,weights=weights)
            if line in held:
                ids = held[line]
                direct = evaluate(line,{name:{ids[name]:1.} for name in modes})
                check = dict(samples=ids,direct=direct)
                if direct["status"] == result["status"] == "computed":
                    check["projected_delta_J_Hz"] = {
                        arm:result[arm]["projected_J_Hz"]-direct[arm]["projected_J_Hz"]
                        for arm in ("signal","reference")}
                result["holdout"] = check
            results.append(result)
        if exposure is not None:
            output["exposure"] = _exposure(opened,ports,results,job["planes"][plane],
                                           job["pitch_nm"],strip_cells,**exposure)
        if subspaces is not None:
            for result in results:
                result["complex_weights"] = {
                    name:{k:[float(z.real),float(z.imag)] for k,z in terms.items()}
                    for name,terms in result.pop("weights").items()}
        return dict(output,results=results)


def _subspaces(files, ports, modes, plane, pitch, width, threshold, groups, rtol):
    """Transport the initial frame, preserving its positive E,H Gram matrix."""
    import numpy as np
    from .yee3d import MU, C
    from .yee_current import _pairs
    names = [name for group in groups for name in group]
    if (not groups or any(not isinstance(g,list) or not g for g in groups)
            or len(names)!=len(modes) or set(names)!=set(modes)
            or len(ports)!=sum(map(len,modes.values())) or threshold is None
            or not 0<threshold<=1 or not 0<rtol<1):
        raise ValueError("partition modes, use distinct files and specify minimum overlap")
    maps = {}
    audit = []

    def roots(g):
        d,v = np.linalg.eigh(g)
        if d[0]<=max(rtol**2, len(d)*np.finfo(float).eps)*d[-1] or d[0]<=0:
            raise ValueError("unresolved subspace rank")
        return (v*d**.5)@v.conj().T,(v*d**-.5)@v.conj().T

    for group in groups:
        samples = [sorted(modes[k],key=lambda i:ports[i]["wavelength_nm"]) for k in group]
        axes = [[ports[i]["wavelength_nm"] for i in col] for col in samples]
        if len(axes[0])<2 or any(axis!=axes[0] for axis in axes):
            raise ValueError("align at least two common wavelengths per subspace")
        m = len(group)
        transform = np.eye(m,dtype=complex)
        trace = []
        previous = None
        for keys in zip(*samples):
            if previous is not None:
                pair = {k:ports[k] for k in previous+keys}
                gram = np.zeros((2*m,2*m),complex)
                for values in _strips(files,pair,plane,pitch,None,width):
                    values[:,1] *= MU*C
                    fields = values.reshape(2*m,-1)
                    gram += fields.conj()@fields.T
                root,ia = roots(gram[:m,:m])
                _,ib = roots(gram[m:,m:])
                u,s,vh = np.linalg.svd(ib@gram[m:,:m]@ia)
                if s[-1]<threshold:
                    raise ValueError("unresolved principal overlap")
                transform = ib@u@vh@root@transform
                trace.append(dict(samples=list(keys),principal_cosines=s.tolist(),
                                  transform=_pairs(transform)))
            for j,k in enumerate(keys):
                maps[k] = dict(zip(keys,transform[:,j]))
            previous = keys
        audit.append(dict(modes=group,steps=trace))
    return maps,audit


def _align(files, ports, modes, plane, pitch, width, threshold):
    """Parallel transport of each named field using a positive E,H norm."""
    import numpy as np
    from .yee3d import MU, C
    if not 0 < threshold <= 1 or len(ports) != sum(map(len, modes.values())):
        raise ValueError("use disjoint mode samples and a positive minimum overlap at most one")
    registered = dict(ports)
    audit = {}
    for mode, keys in modes.items():
        ordered = sorted(keys, key=lambda k:ports[k]["wavelength_nm"])
        audit[mode] = []
        for a,b in zip(ordered,ordered[1:]):
            pair = {a:registered[a], b:registered[b]}
            gram = np.zeros((2,2), complex)
            for values in _strips(files,pair,plane,pitch,None,width):
                values[:,1] *= MU*C
                v = values.reshape(2,-1)
                gram += v.conj()@v.T
            norm = np.sqrt(gram.diagonal().real).prod()
            if not norm or not np.isfinite(norm) or not abs(gram[0,1]) or abs(gram[0,1]) < threshold*norm:
                raise ValueError("unresolved spectral phase overlap")
            correction = float(-np.angle(gram[0,1]))
            registered[b] = dict(ports[b], phase_rad=ports[b]["phase_rad"]+correction)
            audit[mode].append(dict(previous=a,sample=b,correction_rad=correction,
                                    overlap=float(abs(gram[0,1])/norm)))
    return registered, audit


def _exposure(files, ports, results, plane, pitch, width, *, weights_Hz, gates_s):
    """Rebuild projected E,H across lines on a joint spatial partition."""
    import numpy as np
    from .stack_reader import _gate, _numbers
    from .yee_modes import _complex
    n = len(results)
    if (len(weights_Hz)!=n or not _numbers(weights_Hz) or min(weights_Hz)<0
            or not any(weights_Hz) or not gates_s
            or any(not _numbers([a,b]) or b<=a for a,b in gates_s)):
        raise ValueError("give frequency widths in requested line order and increasing gates")
    if any(r["status"] != "computed" or r["rank"] != len(r["names"]) for r in results):
        return dict(status="unresolved",reason="dependent or singular mode basis")
    names = results[0]["names"]
    m = len(names)
    freq = [299792458e9/r["wavelength_nm"] for r in results]
    keys = list(dict.fromkeys(k for r in results for terms in r["weights"].values() for k in terms))
    sources = {k:ports[k] for k in keys}
    mix = np.array([[r["weights"][name].get(k,0.) for k in keys]
                    for r in results for name in names])
    # Integrate each ordered E_i x H_j* separately. The bilinear form
    # can have nonzero off-diagonal entries even at one frequency.
    matrix = np.zeros((n*m,n*m), complex)
    for fields in _strips(files,sources,plane,pitch,None,width):
        e,h = np.einsum("ik,kacx->aicx",mix,fields)
        matrix += e[:,0]@h[:,1].conj().T-e[:,1]@h[:,0].conj().T
    matrix *= 2*(pitch*1e-9)**2
    gates = []
    for a,b in gates_s:
        kernel = np.array([[_gate(i,j,a,b) for j in freq] for i in freq])
        gate = dict(gate_s=[a,b])
        for arm in ("signal","reference"):
            c = np.concatenate([w*_complex(r[arm]["coefficients"]) for w,r in zip(weights_Hz,results)])
            terms = (matrix*c[:,None]*c.conj()).reshape(n,m,n,m)
            energy = (terms*kernel[:,None,:,None]).real
            lines = energy.sum(axis=(1,3))
            diagonal = energy.transpose(0,2,1,3)[np.arange(n),np.arange(n)]
            same = diagonal.trace(axis1=1,axis2=2).sum()
            channel = energy.transpose(1,3,0,2).sum(axis=(2,3))
            gate[arm] = dict(signed_J=float(lines.sum()),single_J=float(same),
                interference_J=float(diagonal[:,~np.eye(m,dtype=bool)].sum()),
                beat_J=float(lines[~np.eye(n,dtype=bool)].sum()),
                by_mode_pair_J=channel.tolist())
        gates.append(gate)
    return dict(status="computed",weights_Hz=weights_Hz,names=names,gates=gates)
