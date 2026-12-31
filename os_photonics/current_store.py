"""Checkpoint independent open-lattice spectral lines and form new receiver maps."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

from . import receiver_store as maps
from .result_pages import _encode
from .study import engine


def example():
    from . import yee_remote
    remote = yee_remote.example()
    del remote["windows"], remote["wavelength_nm"]
    return dict(remote=remote, wavelengths_nm=[550,600,450])


def prepare(directory, *, remote, wavelengths_nm, max_bytes=None):
    """Save shared inputs. No Green function or linear system is evaluated here."""
    from . import yee3d
    maps._budget(max_bytes)
    if "wavelength_nm" in remote:
        raise ValueError("specify wavelengths_nm separately")
    dt = remote["courant"]*remote["pitch_nm"]*1e-9/yee3d.C
    yee3d._windows(wavelengths_nm,None,remote["steps"],dt)
    job = dict(format="current-store/1", remote=remote, wavelengths_nm=wavelengths_nm,
               engine=engine())
    root = Path(directory)
    root.mkdir(mode=0o700)
    size = maps._put(root/"job",job,max_bytes)
    return dict(lines=len(wavelengths_nm), bytes=size)


def _job(root):
    job = maps._get(root/"job")
    if job["format"] != "current-store/1":
        raise ValueError("unknown current store")
    return job, sha256(_encode(job)).hexdigest()


def _record(root, job, key, line):
    if type(line) is not int or not 0 <= line < len(job["wavelengths_nm"]):
        raise ValueError("invalid spectral line")
    item = maps._get(root/f"{line}.line")
    if (item["key"] != key or item["line"] != line or
            item["summary"]["wavelength_nm"] != job["wavelengths_nm"][line]):
        raise ValueError("wrong spectral line registration")
    return item


def read(directory, *, line):
    """Load one verified state and its common inputs with just standard Python."""
    root = Path(directory)
    job, key = _job(root)
    return dict(job=job, **_record(root,job,key,line))


def resume(directory, *, limit=None, max_bytes=None):
    """Commit at most limit new records. Unsupported lines retain their diagnostics."""
    from . import yee_remote
    maps._budget(max_bytes)
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("expected nonnegative limit")
    root = Path(directory)
    job, key = _job(root)
    size = (root/"job").stat().st_size
    waves = job["wavelengths_nm"]
    status = [None]*len(waves)
    missing = []
    for i in range(len(waves)):
        path = root/f"{i}.line"
        if path.exists():
            status[i] = _record(root,job,key,i)["summary"]["status"]
            size += path.stat().st_size
        else:
            missing.append(i)
    if max_bytes is not None and size > max_bytes:
        raise ValueError("max_bytes exceeded")
    batch = missing[:limit]
    if batch:
        if engine() != job["engine"]:
            raise ValueError("resume with matching installation")
        error, solve = yee_remote._setup(**job["remote"])
        if error:
            return dict(error, complete=False, written=0, remaining=len(missing), bytes=size)
        for i in batch:
            summary, state = solve(waves[i],freeze=True)
            item = dict(key=key,line=i,summary=summary,state=state)
            size += maps._put(root/f"{i}.line",item,None if max_bytes is None else max_bytes-size)
            status[i] = summary["status"]
            del item, state, summary
    return dict(complete=len(batch)==len(missing),written=len(batch),bytes=size,
                remaining=len(missing)-len(batch),status=status,wavelengths_nm=waves,key=key)


def write(directory, *, remote, wavelengths_nm, max_bytes=None):
    prepare(directory, remote=remote, wavelengths_nm=wavelengths_nm, max_bytes=max_bytes)
    return resume(directory,max_bytes=max_bytes)


def _load(directory,line):
    root = Path(directory)
    job, key = _job(root)
    item = _record(root,job,key,line)
    if item["state"] is None:
        raise ValueError(item["summary"]["status"])
    runtime = engine()
    for module in ("open3d.py","yee3d.py","yee_current.py","yee_remote.py"):
        if job["engine"]["files_sha256"][module] != runtime["files_sha256"][module]:
            raise ValueError("incompatible field solver")
    remote = dict(job["remote"],wavelength_nm=job["wavelengths_nm"][line])
    return remote, dict(item,engine=job["engine"])


def restore(directory, *, line):
    """Like yee_remote.prepare, but propagate archived currents without a material solve."""
    from . import yee_remote
    remote, item = _load(directory,line)
    return item["summary"], yee_remote._restore(remote,item["state"])


def receive(directory, *, line, destination, planes, tile_shape, limit=None, max_bytes=None):
    """Start a self-contained map. Continue with receiver_store.resume on destination."""
    remote, item = _load(directory,line)
    maps._register(destination,remote,planes,tile_shape,max_bytes,frozen=item)
    return maps.resume(destination,limit=limit,max_bytes=max_bytes)


if __name__ == "__main__":
    if sys.argv[1:] == ["--example"]:
        print(json.dumps(example()))
    else:
        actions = dict(prepare=prepare,resume=resume,write=write,read=read,receive=receive)
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("action",choices=actions)
        parser.add_argument("directory")
        args = parser.parse_args()
        print(json.dumps(actions[args.action](args.directory,**json.load(sys.stdin)),allow_nan=False))
