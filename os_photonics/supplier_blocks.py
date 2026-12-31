"""Offline independent prior partitions. Use a trusted local directory."""
import hashlib
import json
import os
from pathlib import Path
import tempfile


def _encode(data):
    return json.dumps(data,allow_nan=False,separators=(",",":")).encode()


def _digest(data):
    return hashlib.sha256(_encode(data)).hexdigest()


def _plan(case,depth):
    if type(depth)!=int or depth<0 or "prefix" in case:
        raise ValueError("require nonnegative depth and whole prior")
    # Preserve input order because equal-width gain tie breaks depend on it.
    versions = [_digest(Path(__file__).with_name(name+".py").read_text())
                for name in ("supplier_band","supplier_phase")]
    return _digest([case,depth,versions])


def _path(directory,depth,index):
    if type(index)!=int or not 0<=index<2**depth:
        raise ValueError("invalid partition")
    return Path(directory)/f"part-{index}.json"


def _load(path,plan,index):
    row = json.loads(path.read_bytes())
    if (row["plan"]!=plan or row["index"]!=index or
            row["digest"]!=_digest([plan,index,row["result"]])):
        raise ValueError("different study or damaged block")
    return row["result"]


def read(*, directory,case,depth,index):
    plan = _plan(case,depth)
    return _load(_path(directory,depth,index),plan,index)


def resume(*, directory,case,depth,indices=None):
    """Publish complete files without replacing another worker's output."""
    from .supplier_band import solve
    plan = _plan(case,depth)
    Path(directory).mkdir(parents=True,exist_ok=True)
    written = reused = 0
    for i in range(2**depth) if indices is None else indices:
        path = _path(directory,depth,i)
        if not path.exists():
            result = solve(**case,prefix=format(i,f"0{depth}b") if depth else "")
            row = dict(plan=plan,index=i,digest=_digest([plan,i,result]),result=result)
            with tempfile.NamedTemporaryFile(dir=directory) as stream:
                stream.write(_encode(row))
                stream.flush()
                try:
                    os.link(stream.name,path)
                    written += 1
                    continue
                except FileExistsError:
                    pass
        _load(path,plan,i)
        reused += 1
    return dict(written=written,reused=reused)


def collect(*, directory,case,depth):
    """Require the complete prefix cover before returning a global hull."""
    plan = _plan(case,depth)
    bands = {}
    status = "incompatible"
    for i in range(2**depth):
        row = _load(_path(directory,depth,i),plan,i)
        if status=="incompatible" or row["status"]=="compatible":
            status = row["status"]
        for name,fields in row["bands"].items():
            target = bands.setdefault(name,{})
            for key,(lo,hi) in fields.items():
                a,b = target.get(key,(lo,hi))
                target[key] = [min(a,lo),max(b,hi)]
    return dict(status=status,bands=bands,partitions=2**depth)
