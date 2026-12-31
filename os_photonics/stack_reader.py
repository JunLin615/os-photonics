"""Detached standard-library reader for trusted stratified receiver archives."""
import argparse
import cmath
from hashlib import sha256
import json
import math
from pathlib import Path
import sys


def _load(path):
    digest, _, raw = path.read_bytes().partition(b"\n")
    key = sha256(raw).hexdigest()
    if key.encode() != digest:
        raise ValueError(f"damaged {path.name}")
    return json.loads(raw), key


def _open(directory, kind="map"):
    root = Path(directory)
    job, key = _load(root/"job")
    if job["format"] != f"stack-{kind}/1" and not (kind=="map" and job["format"]=="stack-map/2"):
        raise ValueError("wrong archive type")
    return root, job, key


def _check(job, line):
    if type(line) is not int or not 0 <= line < len(job["wavelengths_nm"]):
        raise ValueError("invalid spectral line")


def _record(root, job, key, line):
    _check(job, line)
    row, digest = _load(root/f"{line}.line")
    if (row["key"] != key or row["line"] != line or
            row["wavelength_nm"] != job["wavelengths_nm"][line]):
        raise ValueError("misregistered line")
    return row, digest


def read(directory, *, line):
    """Inspect one verified material solution without importing a solver."""
    root, job, key = _open(directory, "bank")
    return dict(job=job, **_record(root, job, key, line)[0])


def summary(directory, *, line):
    """Read line energetics. This does not check for complete field coverage."""
    root, job, key = _open(directory)
    return _record(root, job, key, line)[0]["summary"]


def _tiles(job, plane):
    if type(plane) is not int or not 0 <= plane < len(job["planes"]):
        raise ValueError("invalid plane")
    p = job["planes"][plane]
    a, b = p["first"]
    m, n = p["shape"]
    u, v = job["tile_shape"]
    for i in range(0, m, u):
        for j in range(0, n, v):
            yield f"{plane}-{i}-{j}", dict(p, first=[a+i,b+j], shape=[min(u,m-i),min(v,n-j)])


def _tile(path, digest, region):
    item, _ = _load(path)
    if item["line_sha256"] != digest or item["region"] != region:
        raise ValueError("misregistered field")
    return item["fields"]


def stream(directory, *, lines, plane):
    """Yield corresponding rectangles together. Consume to exhaustion for coverage."""
    root, job, key = _open(directory)
    if not lines or len(set(lines)) != len(lines):
        raise ValueError("expected distinct lines")
    keys = []
    for i in lines:
        row, digest = _record(root, job, key, i)
        if row["summary"]["status"] != "computed":
            raise ValueError(row["summary"]["status"])
        keys.append(digest)
    for name, region in _tiles(job, plane):
        yield region, [_tile(root/f"{i}-{name}.tile", k, region) for i,k in zip(lines,keys)]


def _gate(fi, fj, start, stop):
    # exp(-i wt) E_i H_j*, exact rectangular shutter integral
    phase = math.pi*(fi-fj)*(stop-start)
    sinc = math.sin(phase)/phase if phase else 1.
    return (stop-start)*sinc*cmath.exp(-1j*math.pi*(fi-fj)*(start+stop))


def expose(directory, *, plane, mixture, weights_Hz, gates_s):
    """Integrate the real, signed +z envelope flux of a finite frequency sum."""
    root, job, key = _open(directory)
    waves = job["wavelengths_nm"]
    if (len(weights_Hz) != len(waves) or not any(weights_Hz) or
            any(type(x) not in (float,int) or not 0 <= x < math.inf for x in weights_Hz)
            or not gates_s or any(not math.isfinite(a) or not a < b < math.inf for a,b in gates_s)):
        raise ValueError("give nonnegative frequency widths and finite increasing gate endpoints")
    lines = [i for i,w in enumerate(weights_Hz) if w]
    gaps = {}
    for i in lines:
        status = _record(root, job, key, i)[0]["summary"]["status"]
        if status != "computed":
            gaps[str(i)] = status
    if gaps:
        return dict(status="uncovered", gaps=gaps)
    frequencies = [299792458e9/waves[i] for i in lines]
    area = (job["pitch_nm"]*1e-9)**2
    pairs = [(i,j) for i in range(len(lines)) for j in range(len(lines))]
    totals = {}
    for region, fields in stream(directory, lines=lines, plane=plane):
        for label in ("signal","reference"):
            vectors = []
            for f in fields:
                data = f[mixture][label]
                def components(k):
                    return [[complex(*z) for row in a for z in row] for a in data[k]]
                vectors.append((*components("E_V_s_m"),*components("H_A_s_m")))
            for i,j in pairs:
                ex,ey,_,_ = vectors[i]
                _,_,hx,hy = vectors[j]
                s = sum(x*v.conjugate()-y*u.conjugate() for x,y,u,v in zip(ex,ey,hx,hy))
                k = label,i,j
                totals[k] = totals.get(k,0j) + s
    results = []
    for a,b in gates_s:
        row = dict(gate_s=[a,b])
        for label in ("signal","reference"):
            values = [2*area*weights_Hz[lines[i]]*weights_Hz[lines[j]]*
                      (totals[label,i,j]*_gate(frequencies[i],frequencies[j],a,b)).real
                      for i,j in pairs]
            row[label] = dict(signed_J=math.fsum(values),
                              diagonal_J=math.fsum(v for v,(i,j) in zip(values,pairs) if i==j),
                              beat_J=math.fsum(v for v,(i,j) in zip(values,pairs) if i!=j))
        results.append(row)
    return dict(status="computed", key=key, lines=lines, mixture=mixture, plane=plane,
                weights_Hz=weights_Hz, gates=results)


def _numbers(values):
    return all(type(x) in (int,float) and math.isfinite(x) for x in values)


def _spectrum(root, job, key, weights):
    if (len(weights)!=len(job["wavelengths_nm"]) or not _numbers(weights)
            or min(weights)<0 or not any(weights)):
        raise ValueError("give a nonnegative width per line and at least one positive width")
    rows, gaps = {}, {}
    for i,w in enumerate(weights):
        if w:
            row, _ = _record(root,job,key,i)
            rows[i] = row["summary"]
            if rows[i]["status"]!="computed":
                gaps[str(i)] = rows[i]["status"]
    return rows, gaps


def _contact(directory, job, lines, contact):
    """Stream equal-size images in lockstep, translating each first pixel to (0,0)."""
    paths = contact["paths"]
    if not paths:
        raise ValueError("empty optical channel")
    streams, factors = [], []
    waves = job["wavelengths_nm"]
    for path in paths:
        plane = path["plane"]
        if type(plane)!=int or not 0<=plane<len(job["planes"]):
            raise ValueError("invalid plane")
        if job["planes"][plane]["shape"]!=job["planes"][paths[0]["plane"]]["shape"]:
            raise ValueError("match coherent image dimensions")
        if path["field"] not in ("signal","reference"):
            raise ValueError("name signal or reference")
        gains, lengths = path["amplitude"],path["opl_nm"]
        if (len(gains)!=len(waves) or len(lengths)!=len(waves) or not _numbers(lengths)
                or any(len(z)!=2 or not _numbers(z) for z in gains)):
            raise ValueError("give complex transmission and extra optical path per wavelength")
        factors.append([complex(*gains[i])*cmath.exp(2j*math.pi*math.remainder(lengths[i],waves[i])/waves[i])
                        for i in lines])
        streams.append(stream(directory,lines=lines,plane=plane))
    n = len(lines)
    totals = [[0j]*n for _ in lines]
    for images in zip(*streams):
        vectors = []
        for k in range(n):
            fields = [data[k][path["mixture"]][path["field"]] for (_,data),path in zip(images,paths)]
            def component(name,axis):
                arrays = ([complex(*z) for row in d[name][axis] for z in row] for d in fields)
                return [sum(f[k]*z for f,z in zip(factors,sample)) for sample in zip(*arrays)]
            vectors.append([component(name,axis) for name in ("E_V_s_m","H_A_s_m") for axis in (0,1)])
        for i,(ex,ey,_,_) in enumerate(vectors):
            for j,(_,_,hx,hy) in enumerate(vectors):
                totals[i][j] += sum(x*v.conjugate()-y*u.conjugate() for x,y,u,v in zip(ex,ey,hx,hy))
    return totals


def _terminal(rows, contact, area):
    """Receive a calibrated coherent superposition at the output of a finite lead."""
    amps = []
    for i,row in rows.items():
        if "terminal" not in row:
            raise ValueError("requires a map with terminal loads")
        out = row["terminal"]["feedback"]["transmitted_sqrt_J_Hz"]
        v = contact["analyzer"][i]
        if len(v)!=len(out) or any(len(z)!=2 or not _numbers(z) for z in v):
            raise ValueError("analyzer must cover the transmitted channels")
        if math.fsum(abs(complex(*z))**2 for z in v)>1+1e-12:
            raise ValueError("active output analyzer")
        amps.append(sum(complex(*a).conjugate()*complex(*b) for a,b in zip(v,out)))
    # Power amplitudes already carry the one-sided normalization.
    return [[a*b.conjugate()/(2*area) for b in amps] for a in amps]


def detect(directory, *, contacts, weights_Hz, gates_s):
    """Steady signed flux and one-pole electronics, with optional known initial current."""
    root, job, key = _open(directory)
    rows, gaps = _spectrum(root,job,key,weights_Hz)
    if gaps:
        return dict(status="uncovered",gaps=gaps,key=key)
    if (not isinstance(contacts,dict) or not contacts or not gates_s or
            any(not _numbers([a,b]) or a>=b for a,b in gates_s)):
        raise ValueError("give named contacts and finite increasing gates")
    lines = list(rows)
    freq = [299792458e9/job["wavelengths_nm"][i] for i in lines]
    area = (job["pitch_nm"]*1e-9)**2
    report = [dict(gate_s=[a,b],contacts={}) for a,b in gates_s]
    for name,c in contacts.items():
        tau, gain, dark, sign = c["tau_s"],c["A_W"],c["dark_A"],c["direction"]
        scale = c.get("weight",1)
        if not _numbers([tau,gain,dark,sign,scale]) or min(tau,gain)<0 or sign not in (-1,1):
            raise ValueError("invalid contact calibration or flux direction")
        initial = c.get("initial")
        if initial is not None:
            t0, current = initial["time_s"],initial["A"]
            if not tau or not _numbers([t0,current]) or any(a<t0 for a,b in gates_s):
                raise ValueError("give positive tau and initialize before all gates")
        if ("paths" in c)==("analyzer" in c):
            raise ValueError("choose aligned images or a lead output analyzer")
        if "analyzer" in c:
            if sign!=1 or len(c["analyzer"])!=len(weights_Hz):
                raise ValueError("transmitted outputs use direction +1 and one analyzer per line")
            totals = _terminal(rows,c,area)
        else:
            totals = _contact(directory,job,lines,c)
        pairs = [(f,g,2*area*sign*weights_Hz[lines[i]]*weights_Hz[lines[j]]*totals[i][j])
                 for i,f in enumerate(freq) for j,g in enumerate(freq)]
        filtered = [(f,g,gain*p/(1-2j*math.pi*(f-g)*tau)) for f,g,p in pairs]
        if initial is not None:
            offset = current-dark-math.fsum((p*cmath.exp(-2j*math.pi*(f-g)*t0)).real
                                             for f,g,p in filtered)
        for gate in report:
            a,b = gate["gate_s"]
            energy = math.fsum((p*_gate(f,g,a,b)).real for f,g,p in pairs)
            beat = math.fsum((p*_gate(f,g,a,b)).real for f,g,p in filtered if f!=g)
            dc = math.fsum(p.real for f,g,p in filtered if f==g)*(b-a)
            transient = 0 if initial is None else (
                -offset*tau*math.exp(-(a-t0)/tau)*math.expm1(-(b-a)/tau))
            charge = math.fsum([dc,beat,dark*(b-a),transient])
            gate["contacts"][name] = dict(signed_J=energy,dc_C=dc,beat_C=beat,dark_C=dark*(b-a),
                                          transient_C=transient,charge_C=charge,weighted_C=scale*charge)
    for gate in report:
        gate["combined_C"] = math.fsum(v["weighted_C"] for v in gate["contacts"].values())
    return dict(status="computed",key=key,lines=lines,weights_Hz=weights_Hz,contacts=contacts,gates=report)


def heat(directory, *, mixture, weights_Hz, repetition_Hz, nodes_m, fractions, frame):
    """Map pulse-integrated absorption to registered lumped thermal nodes."""
    root, job, key = _open(directory)
    rows, gaps = _spectrum(root,job,key,weights_Hz)
    if gaps:
        return dict(status="uncovered",gaps=gaps,key=key)
    if (not _numbers([repetition_Hz]) or repetition_Hz<=0 or not nodes_m
            or not isinstance(frame,str) or not frame.strip()
            or any(len(p)!=3 or not _numbers(p) for p in nodes_m)):
        raise ValueError("register positive repetition rate and thermal nodes in metres")
    loads = [0.]*len(nodes_m)
    bands = {}
    for i,row in rows.items():
        energy = row["energy"][mixture]
        lost = {"voxel":energy["voxel_heat_J_Hz"]}
        for kind in ("layer","depth"):
            for j,value in enumerate(energy.get(kind+"_heat_J_Hz",[])):
                lost[f"{kind}.{j}"] = value
        if "tail_heat_J_Hz" in energy:
            lost["tail"] = energy["tail_heat_J_Hz"]
        if mixture=="loaded" and "terminal" in row:
            lead = row["terminal"]["feedback"]
            for j,(u,v) in enumerate(zip(lead["forward_loss_J_Hz"],lead["reverse_loss_J_Hz"])):
                lost[f"lead.{j}"] = u+v
        if not set(fractions)<=set(lost):
            raise ValueError("unknown absorption region")
        scale = weights_Hz[i]*repetition_Hz
        absorbed = {k:v*scale for k,v in lost.items()}
        residual = {}
        for k,power in absorbed.items():
            f = fractions.get(k,[0.]*len(nodes_m))
            if len(f)!=len(nodes_m) or not _numbers(f) or min(f)<0 or math.fsum(f)>1:
                raise ValueError("nonnegative fractions summing to at most one per region")
            residual[k] = power*(1-math.fsum(f))
            for j,x in enumerate(f):
                loads[j] += x*power
        bands[str(i)] = dict(absorbed_W=absorbed,unmapped_W=residual,source_W=scale*energy["source_J_Hz"],
                             balance_W=scale*energy["balance_J_Hz"],layers=row["layers"],
                             interface=row["interface"],depths_cells=row.get("depths_cells",[]))
        if mixture=="loaded" and "terminal" in row:
            bands[str(i)].update(terminal_source_W=scale*math.fsum(lead["source_work_J_Hz"]),
                                 transmitted_W=scale*math.fsum(lead["transmitted_J_Hz"]),
                                 terminal_unaccounted_W=scale*lead["terminal_unaccounted_J_Hz"],
                                 terminal_residual_W=scale*row["terminal_residual_J_Hz"])
    total = math.fsum(v for d in bands.values() for v in d["absorbed_W"].values())
    missing = math.fsum(v for d in bands.values() for v in d["unmapped_W"].values())
    return dict(status="computed",key=key,mixture=mixture,weights_Hz=weights_Hz,repetition_Hz=repetition_Hz,
                pitch_nm=job["pitch_nm"],frame=frame,nodes_m=nodes_m,fractions=fractions,bands=bands,
                power_W=loads,unmapped_W=missing,absorbed_W=total,mapping_error_W=total-missing-math.fsum(loads))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["read","stream","expose","detect","heat","summary"])
    parser.add_argument("directory")
    args = parser.parse_args()
    params = json.load(sys.stdin)
    if args.action == "stream":
        for region, fields in stream(args.directory, **params):
            print(json.dumps(dict(region=region, fields=fields), allow_nan=False))
        print('{"complete":true}')
    else:
        print(json.dumps(dict(read=read, heat=heat, detect=detect, expose=expose, summary=summary)[args.action](args.directory, **params),
                         allow_nan=False))
