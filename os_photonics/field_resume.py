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
from .field_archive import _prepare, _results, _finish, _raw, _feed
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
    digest,raw = path.read_bytes().split(b"\n",1)
    if hashlib.sha256(raw).hexdigest().encode()!=digest:
        raise ValueError("checkpoint tile digest mismatch")
    data = json.loads(raw)
    tile = data["tile"]
    if (data["key"]!=key or tile["first"]!=window["first"] or tile["shape"]!=window["shape"]
            or tile["full_shape"]!=window["path"]["steps"][-1]["shape"]):
        raise ValueError("checkpoint registration mismatch")
    return data


def resume(directory, *, limit=None):
    """Verify existing tiles, regenerate intermediate planes and solve only missing windows."""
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
        reused = 0
        for window in _windows(job["path"],job["tile_shape"]):
            name = _file(root,window["first"])
            if name.exists():
                _load(name,key,window)
                reused += 1
            else:
                missing.add(tuple(window["first"]))
        count = 0
        if missing:
            with closing(_results(z,job,missing.__contains__)) as tiles:
                for tile in islice(tiles,limit):
                    _commit(_file(root,tile["first"]),dict(key=key,tile=tile,runtime=runtime))
                    count += 1
        else:
            for entry in [job["illumination"],*job["screens"].values()]:
                for _ in _feed(z,entry):
                    pass
        return dict(reused=reused,computed=count,remaining=len(missing)-count)


def assemble(directory, filename):
    """Build a standard replayable archive without recomputing the final field."""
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
            _finish(out,manifest,records())
    return manifest
