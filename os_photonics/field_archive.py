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


def write(filename, *, path, tile_shape, strip_columns, source_shape, illumination, screens=None):
    """Use a fresh ZIP. Each iterable must supply physical lines including newlines."""
    with ZipFile(filename,"x",compression=ZIP_DEFLATED) as z:
        manifest,job = _prepare(z,path,tile_shape,strip_columns,source_shape,illumination,screens)
        with closing(_results(z,job)) as tiles:
            _finish(z,manifest,tiles)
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


def _finish(z,manifest,tiles):
    key = manifest["path_sha256"]
    for line,tile in enumerate(tiles,1):
        j,i = tile["first"]
        args = dict(path=dict(sha256=key),first=tile["first"],shape=tile["shape"])
        payload = _encode(dict(input=dict(utility="aperture_tiles",arguments=args),result=tile))
        z.writestr(f"{line}.json",payload)
        manifest["entries"].append(dict(id=f"{j},{i}",utility="aperture_tiles",ok=True,line=line,
            sha256=hashlib.sha256(payload).hexdigest(),path_sha256=key,
            selected=[dict(path=[k],value=tile[k]) for k in ("first","shape","full_shape","status")]))
    z.writestr("manifest.json",_encode(manifest))



def replay(filename):
    """Verify inputs and outputs then compare regenerated tiles without rounding."""
    from itertools import zip_longest
    with ZipFile(filename) as z:
        manifest = json.loads(z.read("manifest.json"))
        if manifest["schema"]!=SCHEMA:
            raise ValueError("expected a field strip archive")
        key = manifest["path_sha256"]
        raw = z.read(f"paths/{key}.json")
        if hashlib.sha256(raw).hexdigest()!=key:
            raise ValueError("job digest mismatch")
        with closing(_results(z,json.loads(raw))) as tiles:
            for line,(entry,tile) in enumerate(zip_longest(manifest["entries"],tiles),1):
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
                yield dict(id=entry["id"],matches=saved["result"]==tile)
