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
              for label in ("signal","reference")]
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


def spectrum(directory, *, files, ports, lines, plane, mixture, modes, strip_cells=512, rtol=1e-10, holdouts=()):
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
        return dict(ports=ports,modes=modes,results=results)
