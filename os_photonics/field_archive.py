"""Preserve raw one-pass aperture strips and replay output tiles in bounded memory."""
from contextlib import ExitStack, closing
import hashlib
import json
from zipfile import ZIP_DEFLATED, ZipFile

from .archive import _encode
from .aperture_tiles import external
from .study import engine

SCHEMA = "os-photonics/field-strips/1"


def _raw(z, name, lines):
    digest = hashlib.sha256()
    with z.open(name,"w",force_zip64=True) as member:
        for line in lines:
            data = line.encode("utf8") if isinstance(line,str) else line
            if not isinstance(data,bytes):
                raise ValueError("supply text or binary JSONL")
            member.write(data)
            digest.update(data)
    return dict(name=name,sha256=digest.hexdigest())


def _feed(z,entry):
    digest = hashlib.sha256()
    with z.open(entry["name"]) as member:
        for line in member:
            digest.update(line)
            yield line
    if digest.hexdigest()!=entry["sha256"]:
        raise ValueError("strip digest mismatch")


def _results(z,job,include=None,cache=None):
    with ExitStack() as stack:
        def stream(entry):
            return stack.enter_context(closing(_feed(z,entry)))
        screens = {int(k):stream(value) for k,value in job["screens"].items()}
        yield from external(path=job["path"],source_shape=job["source_shape"],
                            tile_shape=job["tile_shape"],strip_columns=job["strip_columns"],
                            illumination=stream(job["illumination"]),screens=screens,include=include,_cache=cache)


def write(filename, *, path, tile_shape, strip_columns, source_shape, illumination, screens=None, page_size=None):
    """Use a fresh ZIP. Each iterable must supply physical lines including newlines."""
    _check_page(page_size)
    with ZipFile(filename,"x",compression=ZIP_DEFLATED) as z:
        manifest,job = _prepare(z,path,tile_shape,strip_columns,source_shape,illumination,screens)
        with closing(_results(z,job)) as tiles:
            _finish(z,manifest,tiles,page_size)
    return manifest


def _prepare(z,path,tile_shape,strip_columns,source_shape,illumination,screens=None):
    feeds = {} if screens is None else screens
    if any(type(i) is not int or not 0<=i<len(path["steps"]) for i in feeds):
        raise ValueError("screen keys are zero-based gap indices")
    manifest = dict(schema=SCHEMA,source=path["source"],engine=engine(),entries=[])
    job = dict(path=path,source_shape=source_shape,strip_columns=strip_columns,tile_shape=tile_shape,
               illumination=_raw(z,"source.jsonl",illumination),
               screens={str(i):_raw(z,f"screen-{i}.jsonl",feeds[i]) for i in sorted(feeds)})
    raw = _encode(job)
    key = manifest["path_sha256"] = hashlib.sha256(raw).hexdigest()
    z.writestr(f"paths/{key}.json",raw)
    return manifest,job


def _check_page(page_size):
    if page_size is not None and (type(page_size) is not int or page_size<1):
        raise ValueError("expected positive integer page_size")


def _entries(z,manifest):
    if manifest["schema"]!="os-photonics/field-strips/2":
        yield from manifest["entries"]
        return
    for number,page in enumerate(manifest["pages"]):
        raw = z.read(f"index/{number}.json")
        if hashlib.sha256(raw).hexdigest()!=page["sha256"]:
            raise ValueError("index digest mismatch")
        entries = json.loads(raw)
        if not isinstance(entries,list) or len(entries)!=page["count"] or not entries:
            raise ValueError("invalid index page")
        yield from entries


def _finish(z,manifest,tiles,page_size=None):
    entries = manifest["entries"]
    if page_size:
        del manifest["entries"]
        manifest.update(schema="os-photonics/field-strips/2",pages=[])
        runtimes = manifest.pop("tile_runtime_indices",None)

    def flush():
        pages = manifest["pages"]
        raw = _encode(entries)
        z.writestr(f"index/{len(pages)}.json",raw)
        pages.append(dict(count=len(entries),sha256=hashlib.sha256(raw).hexdigest()))
        entries.clear()

    key = manifest["path_sha256"]
    for line,tile in enumerate(tiles,1):
        j,i = tile["first"]
        args = dict(path=dict(sha256=key),first=tile["first"],shape=tile["shape"])
        payload = _encode(dict(input=dict(utility="aperture_tiles",arguments=args),result=tile))
        z.writestr(f"{line}.json",payload)
        entries.append(dict(id=f"{j},{i}",utility="aperture_tiles",ok=True,line=line,
            sha256=hashlib.sha256(payload).hexdigest(),path_sha256=key,
            selected=[dict(path=[k],value=tile[k]) for k in ("first","shape","full_shape","status")]))
        if page_size:
            if runtimes is not None:
                entries[-1]["runtime_index"] = runtimes.pop()
            if len(entries)==page_size:
                flush()
    if page_size and entries:
        flush()
    z.writestr("manifest.json",_encode(manifest))



# Prefixes describe stored units. Tangential fields precede field_unit_v_m scaling.
_CHANNELS = {("plane",k) for k in ("ex","ey","field")} | {
    ("ez_V_m",),("H_A_m",),("flux_z_W_m2",),
    *(("detector",k) for k in ("pixel_W","pixel_change_W","active_W","active_change_W"))}


def _compare(saved,current,rules):
    """Keep registration and diagnostics exact. Only declared numeric channels can vary."""
    stats = {}
    failures = 0
    first = None

    def walk(a,b,path):
        nonlocal failures,first
        if isinstance(a,dict) and isinstance(b,dict) and a.keys()==b.keys():
            for k in a:
                walk(a[k],b[k],path+(k,))
            return
        if isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
            for i,(x,y) in enumerate(zip(a,b)):
                walk(x,y,path+(i,))
            return
        key = path[:1] if path[:1] in _CHANNELS else path[:2]
        if key in _CHANNELS and type(a) in (int,float) and type(b) in (int,float):
            label = ".".join(key)
            item = stats.setdefault(label,dict(count=0,max_abs=0.,path=None))
            item["count"] += 1
            delta = abs(a-b)
            if delta>item["max_abs"]:
                item.update(max_abs=delta,path=list(path))
            absolute,relative = rules.get(label,(0.,0.))
            if delta<=max(absolute,relative*max(abs(a),abs(b))):
                return
        elif a==b and type(a) is type(b):
            return
        failures += 1
        if first is None:
            first = list(path)

    walk(saved,current,())
    return dict(channels=stats,within_tolerance=failures==0,mismatches=failures,first_mismatch=first)


def replay(filename,*,tolerances=None):
    """Exact matches always refer to all fields. Optional comparison by channel."""
    from math import isfinite
    current = None
    if tolerances is not None:
        if not isinstance(tolerances,dict) or not set(tolerances)<={".".join(k) for k in _CHANNELS}:
            raise ValueError("unknown field tolerance")
        for rule in tolerances.values():
            if (not isinstance(rule,(list,tuple)) or len(rule)!=2 or
                    any(type(x) not in (float,int) or not isfinite(x) or x<0 for x in rule)):
                raise ValueError("supply nonnegative [absolute,relative] per channel")
        current = engine()
    from itertools import zip_longest
    with ZipFile(filename) as z:
        manifest = json.loads(z.read("manifest.json"))
        if manifest["schema"] not in (SCHEMA,"os-photonics/field-strips/2"):
            raise ValueError("expected a field strip archive")
        key = manifest["path_sha256"]
        raw = z.read(f"paths/{key}.json")
        if hashlib.sha256(raw).hexdigest()!=key:
            raise ValueError("job digest mismatch")
        with closing(_results(z,json.loads(raw))) as tiles:
            for line,(entry,tile) in enumerate(zip_longest(_entries(z,manifest),tiles),1):
                if entry is None or tile is None:
                    raise ValueError("incomplete tile list")
                data = z.read(f"{line}.json")
                if hashlib.sha256(data).hexdigest()!=entry["sha256"]:
                    raise ValueError("tile digest mismatch")
                saved = json.loads(data)
                j,i = tile["first"]
                args = dict(path=dict(sha256=key),first=tile["first"],shape=tile["shape"])
                if (entry["path_sha256"]!=key or entry["line"]!=line or entry["id"]!=f"{j},{i}"
                        or saved["input"]!=dict(utility="aperture_tiles",arguments=args)):
                    raise ValueError("tile registration mismatch")
                report = dict(id=entry["id"],matches=saved["result"]==tile)
                if current is not None:
                    original = manifest["engine"]
                    runtime = {k:v for k,v in original.items() if k!="files_sha256"}
                    if "runtime_index" in entry:
                        runtime = manifest["tile_runtimes"][entry["runtime_index"]]
                    elif "tile_runtime_indices" in manifest:
                        idx = manifest["tile_runtime_indices"][line-1]
                        runtime = manifest["tile_runtimes"][idx]
                    report.update(_compare(saved["result"],tile,tolerances),
                                  worker=runtime,replay_runtime={k:v for k,v in current.items()
                                                                if k!="files_sha256"},
                                  same_sources=current["files_sha256"]==original["files_sha256"])
                yield report


if __name__=="__main__":
    import argparse
    cli = argparse.ArgumentParser(description="Audit a trusted field-strips ZIP by channel")
    cli.add_argument("filename")
    cli.add_argument("--tolerances",type=json.loads,default={})
    args = cli.parse_args()
    failed = False
    for report in replay(args.filename,tolerances=args.tolerances):
        print(json.dumps(report,allow_nan=False))
        failed |= not report["within_tolerance"]
    raise SystemExit(int(failed))
