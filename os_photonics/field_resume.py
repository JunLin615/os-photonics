"""Portable raw input bundle and independently committed final observation tiles."""
import hashlib
import json
import os
from contextlib import closing
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile

from .aperture_tiles import _windows
from .archive import _encode
from .field_archive import _prepare, _results, _finish, _check_page, _raw, _feed
from .study import engine

_FORMAT = "os-photonics/field-checkpoint/1"


def prepare(directory, **inputs):
    """Capture the original line streams once in a new, private directory."""
    root = Path(directory)
    root.mkdir(mode=0o700)
    with ZipFile(root/"inputs.zip","x",compression=ZIP_DEFLATED) as z:
        manifest,_ = _prepare(z,**inputs)
        z.writestr("checkpoint.json",_encode(dict(schema=_FORMAT,manifest=manifest)))
    return manifest["path_sha256"]


def _read(z):
    header = json.loads(z.read("checkpoint.json"))
    if header["schema"] != _FORMAT:
        raise ValueError("unknown checkpoint format")
    manifest = header["manifest"]
    key = manifest["path_sha256"]
    raw = z.read(f"paths/{key}.json")
    if hashlib.sha256(raw).hexdigest()!=key:
        raise ValueError("checkpoint job mismatch")
    return manifest,json.loads(raw)


def _registration(manifest):
    return hashlib.sha256(_encode([manifest["path_sha256"],manifest["engine"]["files_sha256"]])).hexdigest()


def _file(root,first):
    return root/f"{first[0]}-{first[1]}.tile"


def _commit(path,data):
    # A crash leaves at most an unregistered temporary file. Never replace
    # an existing tile, even when another worker wins the race.
    raw = _encode(data)
    with NamedTemporaryFile(dir=path.parent,delete=False) as f:
        f.write(hashlib.sha256(raw).hexdigest().encode()+b"\n"+raw)
    temp = Path(f.name)
    try:
        os.link(temp,path)
    finally:
        temp.unlink()


def _load(path,key,window):
    data = _verified(path)
    tile = data["tile"]
    if (data["key"]!=key or tile["first"]!=window["first"] or tile["shape"]!=window["shape"]
            or tile["full_shape"]!=window["path"]["steps"][-1]["shape"]):
        raise ValueError("checkpoint registration mismatch")
    return data


def _verified(path):
    digest,raw = path.read_bytes().split(b"\n",1)
    if hashlib.sha256(raw).hexdigest().encode()!=digest:
        raise ValueError("checkpoint digest mismatch")
    return json.loads(raw)


class _Pause(Exception):
    pass


class _Planes:
    """Reuse unscreened strips. Bind each plane to all upstream field bytes."""
    def __init__(self,root,key,runtime,limit):
        self.root,self.runtime,self.limit = root,runtime,limit
        self.computed = self.reused = self.index = 0
        self.chain = hashlib.sha256(key.encode())
        self.runtimes = []

    def __call__(self,index,j,i,width,propagate):
        if self.index!=index:
            self.index = index
            self.parent = self.chain.hexdigest()
        path = self.root/f"{index}-{j}-{i}.strip"
        expected = [self.parent,index,j,i,width]
        if path.exists():
            data = _verified(path)
            if data["registration"]!=expected:
                raise ValueError("intermediate field registration mismatch")
            self.reused += 1
        else:
            if self.limit is not None and self.computed>=self.limit:
                raise _Pause
            data = dict(registration=expected,plane=propagate(),runtime=self.runtime)
            _commit(path,data)
            self.computed += 1
        self.chain.update(hashlib.sha256(_encode(data["plane"])).digest())
        if data["runtime"] not in self.runtimes:
            self.runtimes.append(data["runtime"])
        return data["plane"]


def resume(directory, *, limit=None, cache_planes=False, strip_limit=None, shard=None):
    """Verify tiles and optionally persist intermediate propagation strip by strip."""
    if shard is not None and (not isinstance(shard,(list,tuple)) or len(shard)!=2
            or any(type(i) is not int for i in shard) or not 0<=shard[0]<shard[1]):
        raise ValueError("shard requires zero-based index and positive worker count")
    if type(cache_planes) is not bool or (strip_limit is not None and
            (not cache_planes or type(strip_limit) is not int or strip_limit<=0)):
        raise ValueError("strip_limit requires cache_planes=True and a positive count")
    if limit is not None and (type(limit) is not int or limit<=0):
        raise ValueError("limit must be a positive tile count")
    root = Path(directory)
    with ZipFile(root/"inputs.zip") as z:
        manifest,job = _read(z)
        key = _registration(manifest)
        current = engine()
        if current["files_sha256"]!=manifest["engine"]["files_sha256"]:
            raise ValueError("use the original solver sources")
        runtime = {k:v for k,v in current.items() if k!="files_sha256"}
        missing = set()
        reused = skipped = 0
        for index,window in enumerate(_windows(job["path"],job["tile_shape"])):
            name = _file(root,window["first"])
            if name.exists():
                _load(name,key,window)
                reused += 1
            elif shard is not None and index%shard[1]!=shard[0]:
                skipped += 1
            else:
                missing.add(tuple(window["first"]))
        count = 0
        cache = _Planes(root,key,runtime,strip_limit) if cache_planes else None
        if cache_planes or not missing:
            # Check even downstream streams before a possible early pause.
            for entry in [job["illumination"],*job["screens"].values()]:
                for _ in _feed(z,entry):
                    pass
        if missing:
            with closing(_results(z,job,missing.__contains__,cache)) as tiles:
                try:
                    for tile in islice(tiles,limit):
                        info = runtime if cache is None else dict(runtime,upstream=cache.runtimes)
                        _commit(_file(root,tile["first"]),dict(key=key,tile=tile,runtime=info))
                        count += 1
                except _Pause:
                    pass
        result = dict(reused=reused,computed=count,remaining=len(missing)-count+skipped)
        if shard is not None:
            result.update(shard_remaining=len(missing)-count)
        if cache is not None:
            result.update(strips_reused=cache.reused,strips_computed=cache.computed)
        return result


def assemble(directory, filename, *, page_size=None):
    """Build a standard replayable archive without recomputing the final field."""
    _check_page(page_size)
    root = Path(directory)
    with ZipFile(root/"inputs.zip") as z:
        manifest,job = _read(z)
        key = manifest["path_sha256"]
        runtimes = manifest["tile_runtimes"] = []
        ids = manifest["tile_runtime_indices"] = []
        registration = _registration(manifest)

        def records():
            for window in _windows(job["path"],job["tile_shape"]):
                data = _load(_file(root,window["first"]),registration,window)
                runtime = data["runtime"]
                if runtime not in runtimes:
                    runtimes.append(runtime)
                ids.append(runtimes.index(runtime))
                yield data["tile"]

        with ZipFile(filename,"x",compression=ZIP_DEFLATED) as out:
            for entry in [job["illumination"],*job["screens"].values()]:
                _raw(out,entry["name"],_feed(z,entry))
            path = f"paths/{key}.json"
            out.writestr(path,z.read(path))
            _finish(out,manifest,records(),page_size)
    return manifest

def collect(directory, workers):
    """Import verified final windows from closed worker copies, never overwrite."""
    root = Path(directory)
    copied = duplicates = 0
    with ZipFile(root/"inputs.zip") as z:
        manifest,job = _read(z)
        key = _registration(manifest)
    for worker in workers:
        child = Path(worker)
        with ZipFile(child/"inputs.zip") as z:
            other,_ = _read(z)
            if _registration(other)!=key:
                raise ValueError("worker job mismatch")
        for window in _windows(job["path"],job["tile_shape"]):
            tile = _file(child,window["first"])
            if not tile.exists():
                continue
            data = _load(tile,key,window)
            dest = root/tile.name
            if dest.exists():
                if _encode(_load(dest,key,window)["tile"])!=_encode(data["tile"]):
                    raise ValueError("different results for the same window")
                duplicates += 1
            else:
                _commit(dest,data)
                copied += 1
    return dict(copied=copied,duplicates=duplicates)
