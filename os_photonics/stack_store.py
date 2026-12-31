"""Parallel line checkpoints and tiled receiver maps for stratified devices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import sys

from .receiver_store import _put, _pair
from .stack_reader import _open, _check, _record, _tiles, _tile, read, stream, expose, summary
from .study import engine


def example():
    from .yee_stack import example as single
    case = single()
    del case["windows"], case["wavelength_nm"]
    return dict(case=case, wavelengths_nm=[550,600,450])


def _start(directory, job):
    root = Path(directory)
    root.mkdir(mode=0o700)
    return dict(bytes=_put(root/"job", job, None), lines=len(job["wavelengths_nm"]))


def prepare(directory, *, case, wavelengths_nm, layers_by_line=None):
    """Register shared geometry and excitation histories. Wavelengths are in vacuum."""
    from .yee3d import C, _windows
    if "wavelength_nm" in case or "windows" in case:
        raise ValueError("supply wavelengths separately and windows at render time")
    _windows(wavelengths_nm, None, case["steps"], case["pitch_nm"]*1e-9*case["courant"]/C)
    if layers_by_line is not None:
        geometry = [layer.get("cells") for layer in case["layers"]]
        if (len(layers_by_line) != len(wavelengths_nm) or
                any([layer.get("cells") for layer in stack] != geometry for stack in layers_by_line)):
            raise ValueError("keep the same support geometry at every wavelength")
    return _start(directory, dict(format="stack-bank/1", engine=engine(), case=case,
                                  layers_by_line=layers_by_line,
                                  wavelengths_nm=wavelengths_nm))


def _dispatch(func, directory, job, lines, workers):
    if type(workers) is not int or workers < 1:
        raise ValueError("positive worker count required")
    if lines is None:
        lines = list(range(len(job["wavelengths_nm"])))
    if not lines or len(set(lines)) != len(lines):
        raise ValueError("give distinct line indices")
    for i in lines:
        _check(job, i)
    task = partial(func, directory)
    if workers == 1:
        return list(map(task, lines))
    with ProcessPoolExecutor(min(workers,len(lines))) as pool:
        return list(pool.map(task, lines))


def _fresh(job, i):
    from .yee_stack import freeze
    case = job["case"]
    if job["layers_by_line"] is not None:
        case = dict(case, layers=job["layers_by_line"][i])
    bank = freeze(**case, wavelength_nm=job["wavelengths_nm"][i])
    if bank["status"] == "missing_dependency":
        raise ImportError("install numpy to solve")
    return json.loads(json.dumps(bank, allow_nan=False))


def _solve(directory, i):
    root, job, key = _open(directory, "bank")
    path = root/f"{i}.line"
    size = 0
    if not path.exists():
        if engine()["files_sha256"] != job["engine"]["files_sha256"]:
            raise ValueError("resume with matching source files")
        bank = _fresh(job, i)
        size = _put(path, dict(line=i, wavelength_nm=job["wavelengths_nm"][i], key=key,
                               bank=bank, runtime=engine()), None)
    row, _ = _record(root,job,key,i)
    return dict(line=i, status=row["bank"]["status"], bytes_written=size)


def resume(directory, *, lines=None, workers=1):
    return _dispatch(_solve, directory, _open(directory,"bank")[1], lines, workers)


def write(directory, *, case, wavelengths_nm, workers=1, layers_by_line=None):
    prepare(directory, case=case, wavelengths_nm=wavelengths_nm, layers_by_line=layers_by_line)
    return resume(directory, workers=workers)


def register(directory, *, destination, mixtures, planes, tile_shape):
    """One complex mixture dictionary per line, with the same output names."""
    _, job, key = _open(directory,"bank")
    _pair(tile_shape, True)
    if (not planes or max(tile_shape)>24 or len(mixtures)!=len(job["wavelengths_nm"])
            or not all(m and set(m)==set(mixtures[0]) for m in mixtures)):
        raise ValueError("supply matching mixtures and planes with tiles up to 24 by 24")
    for p in planes:
        if set(p)!={"index","first","shape"} or type(p["index"]) is not int:
            raise ValueError("expected index, first and shape")
        _pair(p["first"])
        _pair(p["shape"], True)
    return _start(destination, dict(format="stack-map/1", bank_key=key, mixtures=mixtures,
                  planes=planes, tile_shape=tile_shape, pitch_nm=job["case"]["pitch_nm"],
                  wavelengths_nm=job["wavelengths_nm"]))


def _build(bank, mix):
    from .yee_stack import reweight
    if bank["status"] != "computed":
        return bank, None
    return reweight(bank=bank, mixtures=mix)


def _regions(job):
    for plane in range(len(job["planes"])):
        yield from _tiles(job,plane)


def _render(directory, i, *, destination, audit):
    root, job, key = _open(destination)
    src, spec, source_key = _open(directory,"bank")
    if job["bank_key"] != source_key:
        raise ValueError("wrong spectral archive")
    row, bank_id = _record(src,spec,source_key,i)
    runtime = engine()
    same = row["runtime"] == runtime
    bank = row["bank"]
    if audit:
        fresh = _fresh(spec,i)
        if bank["status"] == fresh["status"] == "computed":
            same_bank = all(bank["payload"][k]==fresh["payload"][k] for k in ("state","summary","case"))
        else:
            same_bank = fresh == bank
        bank = fresh
    elif row["runtime"]["files_sha256"] != runtime["files_sha256"]:
        raise ValueError("render with matching source files")
    summary, reader = _build(bank, job["mixtures"][i])
    path = root/f"{i}.line"
    if not audit and not path.exists():
        _put(path,dict(line=i, key=key, wavelength_nm=job["wavelengths_nm"][i],
                       bank_id=bank_id, runtime=runtime, summary=summary),None)
    old, token = _record(root, job, key, i)
    if old["bank_id"] != bank_id:
        raise ValueError("different bank checkpoint")
    if not audit and old["runtime"] != runtime:
        raise ValueError("finish a partial line with its rendering environment")
    def physical(s):
        return {k:v for k,v in s.items() if k!="bank_sha256"}
    same_summary = physical(old["summary"]) == physical(summary)
    if not audit and not same_summary:
        raise ValueError("changed line summary")
    count = written = differences = 0
    if reader is not None:
        for name, region in _regions(job):
            path = root/f"{i}-{name}.tile"
            count += 1
            if audit or path.exists():
                fields = _tile(path,token,region)
                if audit and fields != reader(**region):
                    differences += 1
            else:
                _put(path,dict(region=region, line_sha256=token, fields=reader(**region)),None)
                written += 1
    result = dict(line=i, status=summary["status"], tiles=count, written=written)
    if audit:
        result.update(same_solver_environment=same, same_map_environment=old["runtime"]==runtime,
                      same_bank=same_bank, same_summary=same_summary, changed_tiles=differences,
                      matches=same_bank and same_summary and differences==0)
    return result


def render(directory, *, destination, lines=None, workers=1):
    """Reweight saved columns and resume a previously registered map."""
    return _dispatch(partial(_render,destination=destination,audit=False),
                     directory, _open(directory,"bank")[1], lines, workers)


def replay(directory, *, destination, lines=None, workers=1):
    """Fresh material solve and exact comparison, independent of runtime equality."""
    return _dispatch(partial(_render,destination=destination,audit=True),
                     directory, _open(directory,"bank")[1], lines, workers)


def project(directory, *, line, plane, mixture, ports, rtol=1e-10):
    """Compress joint E and rotated H columns with the same isometry per block."""
    import numpy as np
    from . import yee_stack, yee_modes, yee_current
    from .yee3d import MU, C
    _, job, _ = _open(directory)
    names = list(ports)
    if not names or any(v not in ("signal","reference") for v in ports.values()):
        raise ValueError("map template mixtures to signal or reference")
    r = None
    for _, (fields,) in stream(directory,lines=[line],plane=plane):
        data = [fields[name][ports[name]] for name in names]
        data.extend(fields[mixture][k] for k in ("signal","reference"))
        e = np.column_stack([yee_modes._complex(d["E_V_s_m"]).ravel() for d in data])
        h = np.stack([yee_modes._complex(d["H_A_s_m"]) for d in data])
        g = MU*C*np.stack((h[:,1],-h[:,0]),axis=1).reshape(len(data),-1).T
        block = np.column_stack((e,g))
        r = np.linalg.qr(block if r is None else np.vstack((r,block)),mode="r")
    # Reuse the dense rank and signed-metric tests on a synthetic layout.
    # Padding the common row space with zeros preserves every cross product.
    def pack(i):
        x = r[:,i]
        y = r[:,len(data)+i]/(MU*C)
        zero = np.zeros_like(x)
        return dict(E_V_s_m=yee_current._pairs(np.stack((x,zero))[:,None,:]),
                    H_A_s_m=yee_current._pairs(np.stack((zero,y))[:,None,:]))
    window = dict(shape=[1,len(r)], signal=pack(len(names)), reference=pack(len(names)+1))
    return yee_stack.project(window=window, pitch_nm=job["pitch_nm"], rtol=rtol,
                             ports={name:pack(i) for i,name in enumerate(names)})


if __name__ == "__main__":
    if sys.argv[1:] == ["--example"]:
        print(json.dumps(example()))
    else:
        actions = dict(prepare=prepare, resume=resume, write=write, register=register,
                       render=render, read=read, summary=summary, expose=expose, project=project, replay=replay)
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("action", choices=actions)
        parser.add_argument("directory")
        args = parser.parse_args()
        result = actions[args.action](args.directory, **json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
        if args.action=="replay" and not all(x["matches"] for x in result):
            sys.exit(1)
