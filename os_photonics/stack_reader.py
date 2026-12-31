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
    if job["format"] != f"stack-{kind}/1":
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["read","stream","expose","summary"])
    parser.add_argument("directory")
    args = parser.parse_args()
    params = json.load(sys.stdin)
    if args.action == "stream":
        for region, fields in stream(args.directory, **params):
            print(json.dumps(dict(region=region, fields=fields), allow_nan=False))
        print('{"complete":true}')
    else:
        print(json.dumps(dict(read=read, expose=expose, summary=summary)[args.action](args.directory, **params),
                         allow_nan=False))
