"""Restartable single-frequency open Yee maps. Use trusted, single-writer directories."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from .result_pages import _encode
from .study import engine


def _put(path, data, budget):
    raw = _encode(data)
    payload = sha256(raw).hexdigest().encode("ascii") + b"\n" + raw
    if budget is not None and len(payload) > budget:
        raise ValueError("max_bytes exceeded")
    with NamedTemporaryFile(dir=path.parent, delete=False, prefix=".writing-") as f:
        try:
            f.write(payload)
            f.flush()
            os.fsync(f.fileno())
            os.link(f.name, path)
        finally:
            os.unlink(f.name)
    return len(payload)


def _get(path):
    checksum, _, raw = path.read_bytes().partition(b"\n")
    if checksum != sha256(raw).hexdigest().encode("ascii"):
        raise ValueError(f"damaged {path.name}")
    return json.loads(raw)


def _pair(value, positive=False):
    if not isinstance(value, list) or len(value) != 2 or any(
            type(i) is not int or (positive and i < 1) for i in value):
        raise ValueError("expected two integer coordinates or positive sizes")
    return value


def _tiles(job, plane, first=None, shape=None):
    if type(plane) is not int or not 0 <= plane < len(job["planes"]):
        raise ValueError("invalid plane")
    p = job["planes"][plane]
    a, b = p["first"]
    m, n = p["shape"]
    u, v = job["tile_shape"]
    if first is None and shape is None:
        first, shape = p["first"], p["shape"]
    x, y = _pair(first)
    h, w = _pair(shape, True)
    if not (a <= x and x+h <= a+m and b <= y and y+w <= b+n):
        raise ValueError("window outside plane")
    for i in range(a+(x-a)//u*u, x+h, u):
        for j in range(b+(y-b)//v*v, y+w, v):
            yield f"{plane}-{(i-a)//u}-{(j-b)//v}.tile", dict(
                p, first=[i,j], shape=[min(u,a+m-i),min(v,b+n-j)])


def _budget(max_bytes):
    if max_bytes is not None and (type(max_bytes) is not int or max_bytes < 0):
        raise ValueError("invalid max_bytes")


def prepare(directory, *, remote, planes, tile_shape, max_bytes=None):
    """Register a new job before starting any field solves."""
    return _register(directory,remote,planes,tile_shape,max_bytes)


def _register(directory,remote,planes,tile_shape,max_bytes,*,frozen=None):
    _budget(max_bytes)
    job = dict(format="receiver-store/1", remote=remote, planes=planes,
               tile_shape=tile_shape, engine=engine())
    if frozen is not None:
        job.update(format="receiver-store/2", frozen=frozen)
    job = json.loads(_encode(job))
    u, v = _pair(job["tile_shape"], True)
    if not isinstance(job["planes"], list) or not planes:
        raise ValueError("supply at least one plane")
    count = 0
    for p in job["planes"]:
        if (set(p) != {"axis","index","first","shape"} or p["axis"] not in ("x","y","z")
                or type(p["index"]) is not int):
            raise ValueError("expected axis, index, first and shape")
        _pair(p["first"])
        m, n = _pair(p["shape"], True)
        count += ((m+u-1)//u)*((n+v-1)//v)
    root = Path(directory)
    root.mkdir(mode=0o700)
    size = _put(root/"job", job, max_bytes)
    return dict(tiles=count, bytes=size)


def _job(root):
    job = _get(root/"job")
    if job["format"] not in ("receiver-store/1","receiver-store/2"):
        raise ValueError("unknown job")
    return job, sha256(_encode(job)).hexdigest()


def _field(root, key, name, region):
    record = _get(root/name)
    if (record["key"] != key or record["name"] != name or
            any(record["field"][k] != v for k,v in region.items())):
        raise ValueError(f"wrong tile registration {name}")
    return record["field"]


def resume(directory, *, limit=None, max_bytes=None):
    """Verify saved rectangles, then fill missing ones with at most one material solve per call."""
    from . import yee_remote
    _budget(max_bytes)
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("expected nonnegative limit")
    root = Path(directory)
    job, key = _job(root)
    if engine() != job["engine"]:
        raise ValueError("resume with matching installation")
    size = (root/"job").stat().st_size
    marker = root/"complete"
    done = marker.exists()
    def regions():
        for p in range(len(job["planes"])):
            yield from _tiles(job, p)

    total = missing = written = 0
    for name, region in regions():
        total += 1
        if (root/name).exists():
            _field(root, key, name, region)
            size += (root/name).stat().st_size
        else:
            missing += 1
    summary_path = root/"summary"
    summary = None
    if summary_path.exists():
        result = _get(summary_path)
        if result["key"] != key:
            raise ValueError("wrong summary")
        summary = result["summary"]
        size += summary_path.stat().st_size
    elif total != missing:
        raise ValueError("missing solve summary")
    if done:
        if missing or _get(marker) != dict(key=key, tiles=total):
            raise ValueError("incomplete archive")
        size += marker.stat().st_size
    if max_bytes is not None and size > max_bytes:
        raise ValueError("max_bytes exceeded")

    def save(path, value):
        nonlocal size
        size += _put(path, value, None if max_bytes is None else max_bytes-size)

    if missing and limit != 0:
        if job["format"] == "receiver-store/2":
            result = job["frozen"]["summary"]
            read = yee_remote._restore(job["remote"], job["frozen"]["state"])
        else:
            result, read = yee_remote.prepare(**job["remote"])
        if read is None:
            return dict(complete=False, written=0, remaining=missing, summary=result, bytes=size)
        if summary is None:
            summary = result
            save(summary_path, dict(key=key, summary=summary))
        elif _encode(summary) != _encode(result):
            raise ValueError("material solve changed")
        for name, region in regions():
            if (root/name).exists():
                continue
            save(root/name, dict(key=key, name=name, field=read(**region)))
            written += 1
            if written == limit:
                break
    if missing == written and not done:
        save(marker, dict(key=key, tiles=total))
    return dict(complete=missing == written, remaining=missing-written,
                written=written, summary=summary, bytes=size)


def write(directory, *, remote, planes, tile_shape, max_bytes=None):
    prepare(directory, remote=remote, planes=planes, tile_shape=tile_shape, max_bytes=max_bytes)
    return resume(directory, max_bytes=max_bytes)


def inspect(directory):
    """Read conventions and diagnostics without loading any field tiles."""
    root = Path(directory)
    job, key = _job(root)
    summary = _get(root/"summary")
    if _get(root/"complete")["key"] != key or summary["key"] != key:
        raise ValueError("archive mismatch")
    return dict(job=job, key=key, summary=summary["summary"])


def stream(directory, *, plane, first=None, shape=None):
    """Yield whole checked tiles touching a requested rectangle in a complete archive."""
    info = inspect(directory)
    yield from _stream(Path(directory), info["job"], info["key"], plane, first, shape)


def _stream(root, job, key, plane, first, shape):
    for name, region in _tiles(job, plane, first, shape):
        yield _field(root, key, name, region)


def replay(directory):
    """Audit all fields exactly, reporting engine and solver changes separately."""
    from . import yee_remote
    root = Path(directory)
    job, key = _job(root)
    summary, read = yee_remote.prepare(**job["remote"])
    if read is None:
        return dict(matches=False, summary=summary)
    checked = changed = 0
    first_change = None
    for plane in range(len(job["planes"])):
        for tile in stream(root, plane=plane):
            region = {k:tile[k] for k in ("axis","index","first","shape")}
            if _encode(read(**region)) != _encode(tile):
                changed += 1
                if first_change is None:
                    first_change = dict(plane=plane, **region)
            checked += 1
    same = _encode(_get(root/"summary")["summary"]) == _encode(summary)
    return dict(job=key, matches=same and not changed, same_engine=job["engine"] == engine(),
                summary_matches=same, checked=checked, changed=changed, first_change=first_change)


def _vector(field, i, j):
    return tuple(complex(*a[i][j]) for k in ("E_V_s_m","H_A_s_m") for a in field[k])


def detect(directory, *, plane, first=None, shape=None):
    """One-sided signed spectral fluence integrated over sampled cells, in J/Hz."""
    root = Path(directory)
    job, key = _job(root)
    totals = dict(signal=Fraction(), reference=Fraction(), scattered=Fraction(), interference=Fraction())
    scale = 2*(job["remote"]["pitch_nm"]*1e-9)**2
    def flux(e, h):
        return scale*(e[0]*h[3].conjugate() - e[1]*h[2].conjugate()).real

    count = 0
    for tile in stream(root, plane=plane, first=first, shape=shape):
        if first is None:
            first, shape = (job["planes"][plane][k] for k in ("first","shape"))
        a, b = tile["first"]
        m, n = tile["shape"]
        x, y = first
        for i in range(max(0,x-a), min(m,x+shape[0]-a)):
            for j in range(max(0,y-b), min(n,y+shape[1]-b)):
                r = _vector(tile["reference"],i,j)
                t = _vector(tile["signal"],i,j)
                s = tuple(p-q for p,q in zip(t,r))
                for label, f in (("signal",t),("reference",r),("scattered",s)):
                    totals[label] += Fraction(flux(f,f))
                totals["interference"] += Fraction(flux(r,s)+flux(s,r))
                count += 1
    if count != shape[0]*shape[1]:
        raise ValueError("incomplete read")
    return dict(job=key, plane=plane, window=dict(job["planes"][plane],first=first,shape=shape),
                samples=count, wavelength_nm=job["remote"]["wavelength_nm"],
                source=job["remote"]["source"], status=_get(root/"summary")["summary"]["status"],
                signed_J_Hz={k:float(v) for k,v in totals.items()})


def project(directory, template, *, plane, template_plane, channel, first=None, shape=None):
    """Use a recorded field as a reciprocal port. Tile layouts may differ."""
    job, key = _job(Path(directory))
    info = inspect(template)
    other, other_key = info["job"], info["key"]
    for attr in ("pitch_nm", "wavelength_nm"):
        if job["remote"][attr] != other["remote"][attr]:
            raise ValueError(f"mismatched {attr}")
    if channel not in ("reference", "signal"):
        raise ValueError("choose a recorded template channel")
    area = (job["remote"]["pitch_nm"]*1e-9)**2
    real = dict(reference=Fraction(), signal=Fraction())
    imag = real.copy()
    power = Fraction()
    samples = 0

    def cross(e, h):
        return e[0]*h[3].conjugate() - e[1]*h[2].conjugate()

    for tile in stream(directory, plane=plane, first=first, shape=shape):
        if first is None:
            first, shape = (job["planes"][plane][k] for k in ("first","shape"))
        begin = [max(a,b) for a,b in zip(first,tile["first"])]
        end = [min(a+b,c+d) for a,b,c,d in zip(first,shape,tile["first"],tile["shape"])]
        extent = [b-a for a,b in zip(begin,end)]
        for port in _stream(Path(template), other, other_key, template_plane, begin, extent):
            if any(port[k] != tile[k] for k in ("axis","index","basis")):
                raise ValueError("mismatched receiver planes")
            x,y = port["first"]
            m,n = port["shape"]
            for i in range(max(x,begin[0]), min(x+m,end[0])):
                for j in range(max(y,begin[1]), min(y+n,end[1])):
                    a = _vector(port[channel],i-x,j-y)
                    power += Fraction(2*area*cross(a,a).real)
                    for k in real:
                        b = _vector(tile[k],i-tile["first"][0],j-tile["first"][1])
                        z = area*(cross(b,a)+cross(a,b).conjugate())
                        real[k] += Fraction(z.real)
                        imag[k] += Fraction(z.imag)
                    samples += 1
    if samples != shape[0]*shape[1] or not float(power):
        raise ValueError("need complete nonzero signed template flux")
    scale = math.copysign(1/math.sqrt(abs(float(power))), float(power))
    channels = {}
    for k in real:
        z = complex(float(real[k]),float(imag[k]))*scale
        channels[k] = dict(amplitude=[z.real,z.imag], overlap_J_Hz=abs(z)**2)
    return dict(job=key, template=other_key, plane=plane, template_plane=template_plane,
                channel=channel, samples=samples, first=first, shape=shape,
                wavelength_nm=job["remote"]["wavelength_nm"],
                status=_get(Path(directory)/"summary")["summary"]["status"],
                template_status=info["summary"]["status"],
                template_signed_J_Hz=float(power), channels=channels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare","resume","write","stream","detect","replay","project","inspect"])
    parser.add_argument("directory")
    args = parser.parse_args()
    options = json.load(sys.stdin)
    if args.action == "stream":
        for field in stream(args.directory, **options):
            print(json.dumps(field, allow_nan=False))
        print('{"complete":true}')
    else:
        call = {"prepare":prepare,"resume":resume,"write":write,"detect":detect,"replay":replay,"project":project,"inspect":inspect}[args.action]
        print(json.dumps(call(args.directory, **options), allow_nan=False))
