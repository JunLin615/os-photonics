"""Parallel line checkpoints and tiled receiver maps for stratified devices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import sys

from .receiver_store import _put, _pair
from .stack_reader import _open, _check, _record, _tiles, _tile, read, stream, expose, summary, detect, heat, _numbers
from .study import engine


def _runtime():
    from .project import _runtime as installed
    import platform
    import sysconfig
    return dict(engine(),**installed(["os-optics","os-physics","shapely","pydantic"]),
                abi=sysconfig.get_config_var("SOABI"),compiler=platform.python_compiler(),
                libc=list(platform.libc_ver()))


def _difference(saved, fresh):
    """First differing leaf and absolute maximum per field, in stored units."""
    out = {}
    def visit(a,b,path):
        if a==b:
            return
        if isinstance(a,dict) and isinstance(b,dict) and a.keys()==b.keys():
            for k,v in a.items():
                visit(v,b[k],path+[k])
        elif isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
            for k,(u,v) in enumerate(zip(a,b)):
                visit(u,v,path+[k])
        else:
            out.setdefault("first",path)
            if _numbers([a,b]):
                channel = next((k for k in path if k in ("E_V_s_m","H_A_s_m")), "other")
                delta = abs(a-b)
                if delta>out.get(channel,{}).get("max_abs",-1):
                    out[channel] = dict(max_abs=delta,path=path,saved=a,fresh=b)
    visit(saved,fresh,[])
    return out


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
    return _start(directory, dict(format="stack-bank/1", engine=_runtime(), case=case,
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
        if _runtime()["files_sha256"] != job["engine"]["files_sha256"]:
            raise ValueError("resume with matching source files")
        bank = _fresh(job, i)
        size = _put(path, dict(line=i, wavelength_nm=job["wavelengths_nm"][i], key=key,
                               bank=bank, runtime=_runtime()), None)
    row, _ = _record(root,job,key,i)
    return dict(line=i, status=row["bank"]["status"], bytes_written=size)


def resume(directory, *, lines=None, workers=1):
    return _dispatch(_solve, directory, _open(directory,"bank")[1], lines, workers)


def write(directory, *, case, wavelengths_nm, workers=1, layers_by_line=None):
    prepare(directory, case=case, wavelengths_nm=wavelengths_nm, layers_by_line=layers_by_line)
    return resume(directory, workers=workers)


def register(directory, *, destination, planes, tile_shape, mixtures=None, networks=None):
    """Register per-line mixtures or reflective networks on one shared geometry."""
    _, job, key = _open(directory,"bank")
    _pair(tile_shape, True)
    if not planes or max(tile_shape)>24 or (mixtures is None)==(networks is None):
        raise ValueError("choose mixtures or networks, with planes and tiles up to 24 by 24")
    if networks is not None:
        if (len(networks)!=len(job["wavelengths_nm"]) or any(
                network["names"]!=list(job["case"]["excitations"]) or
                network["wavelength_nm"]!=w for network,w in zip(networks,job["wavelengths_nm"]))):
            raise ValueError("register terminal order and wavelength on every line")
        inputs = dict(format="stack-map/2",networks=networks)
    else:
        if (len(mixtures)!=len(job["wavelengths_nm"]) or
                not all(m and set(m)==set(mixtures[0]) for m in mixtures)):
            raise ValueError("supply matching mixtures")
        inputs = dict(format="stack-map/1",mixtures=mixtures)
    for p in planes:
        if set(p)!={"index","first","shape"} or type(p["index"]) is not int:
            raise ValueError("expected index, first and shape")
        _pair(p["first"])
        _pair(p["shape"], True)
    return _start(destination, dict(**inputs, bank_key=key,
                  planes=planes, tile_shape=tile_shape, pitch_nm=job["case"]["pitch_nm"],
                  wavelengths_nm=job["wavelengths_nm"]))


def _build(bank, job, i):
    from .yee_stack import reweight
    if bank["status"] != "computed":
        return bank, None
    if job["format"]=="stack-map/1":
        return reweight(bank=bank, mixtures=job["mixtures"][i])
    from .yee_feedback import terminate
    network = job["networks"][i]
    if network["names"]!=bank["payload"]["state"]["names"]:
        raise ValueError("terminal order differs from stored solution")
    term = terminate(bank=bank,**{k:v for k,v in network.items() if k not in ("names","wavelength_nm")})
    term.pop("bank_sha256",None)  # runtime-specific provenance is already stored on the summary
    if term["status"]!="computed":
        return dict(status=term["status"],terminal=term),None
    summary,reader = reweight(bank=bank,mixtures=term.pop("mixtures"))
    summary.update(terminal=term,terminal_residual_J_Hz=(
        term["feedback"]["device_deficit_J_Hz"]-summary["energy"]["loaded"]["source_J_Hz"]))
    return summary,reader


def _regions(job):
    for plane in range(len(job["planes"])):
        yield from _tiles(job,plane)


def _render(directory, i, *, destination, audit, blocks=None):
    root, job, key = _open(destination)
    src, spec, source_key = _open(directory,"bank")
    if job["bank_key"] != source_key:
        raise ValueError("wrong spectral archive")
    row, bank_id = _record(src,spec,source_key,i)
    runtime = _runtime()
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
    summary, reader = _build(bank, job, i)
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
    count = written = 0
    differences = []
    selected = None if blocks is None else set(blocks)
    if selected is not None and (not selected or len(selected)!=len(blocks) or
                                 any(type(b)!=int or b<0 for b in selected)):
        raise ValueError("give unique nonnegative tile indices")
    if reader is not None:
        for number,(name, region) in enumerate(_regions(job)):
            if selected is not None:
                if number not in selected:
                    continue
                selected.remove(number)
            path = root/f"{i}-{name}.tile"
            count += 1
            if audit or path.exists():
                try:
                    fields = _tile(path,token,region)
                except (ValueError,KeyError,FileNotFoundError) as err:
                    if not audit:
                        raise
                    differences.append(dict(block=number,file=path.name,error=type(err).__name__))
                    continue
                if audit:
                    diff = _difference(fields,reader(**region))
                    if diff:
                        differences.append(dict(block=number,file=path.name,**diff))
            else:
                _put(path,dict(region=region, line_sha256=token, fields=reader(**region)),None)
                written += 1
    if selected:
        raise ValueError("requested block unavailable")
    result = dict(line=i, status=summary["status"], tiles=count, written=written)
    if audit:
        result.update(same_solver_environment=same, same_map_environment=old["runtime"]==runtime,
                      same_bank=same_bank, same_summary=same_summary, changed_tiles=len(differences),
                      scope="all" if blocks is None else blocks,diagnostics=differences,
                      changed_solver_keys=sorted(k for k in set(runtime)|set(row["runtime"])
                                                 if runtime.get(k)!=row["runtime"].get(k)),
                      changed_map_keys=sorted(k for k in set(runtime)|set(old["runtime"])
                                              if runtime.get(k)!=old["runtime"].get(k)),
                      matches=same_bank and same_summary and not differences)
    return result


def render(directory, *, destination, lines=None, workers=1):
    """Reweight saved columns and resume a previously registered map."""
    return _dispatch(partial(_render,destination=destination,audit=False),
                     directory, _open(directory,"bank")[1], lines, workers)


def replay(directory, *, destination, lines=None, workers=1, blocks=None):
    """Fresh material solve and exact comparison, independent of runtime equality."""
    return _dispatch(partial(_render,destination=destination,audit=True,blocks=blocks),
                     directory, _open(directory,"bank")[1], lines, workers)


def project(directory, *, line, plane, mixture, ports, rtol=1e-10):
    """Compress joint E and rotated H columns with the same isometry per block."""
    _, job, _ = _open(directory)
    names = list(ports)
    if not names or any(v not in ("signal","reference") for v in ports.values()):
        raise ValueError("map template mixtures to signal or reference")
    def blocks():
        for _, (fields,) in stream(directory,lines=[line],plane=plane):
            data = [fields[name][ports[name]] for name in names]
            data.extend(fields[mixture][k] for k in ("signal","reference"))
            yield data
    return _compress(blocks(),names,job,rtol)


def _overlay(region, pitch, templates, fields):
    """Integrate piecewise-constant fields on the common rectangular subdivision."""
    import numpy as np
    from .yee_modes import _complex
    from .yee_current import _pairs
    grids, data = [], []
    for port in templates.values():
        e,h = (_complex(port[k]) for k in ("E_V_s_m","H_A_s_m"))
        if (e.shape!=h.shape or e.ndim!=3 or e.shape[0]!=2 or min(e.shape)<1
                or len(port["lower_nm"])!=2 or len(port["pitch_nm"])!=2
                or not _numbers([*port["lower_nm"],*port["pitch_nm"],port["phase_rad"]])
                or min(port["pitch_nm"])<=0):
            raise ValueError("give finite x,y edge coordinates, pitches, phase and xy fields")
        grids.append([a+d*np.arange(n+1) for a,d,n in zip(port["lower_nm"],port["pitch_nm"],e.shape[1:])])
        data.append(np.stack((e,h))*np.exp(1j*port["phase_rad"]))
    grids.append([pitch*(a+np.arange(n+1)) for a,n in zip(region["first"],region["shape"])])
    data.extend(np.stack([_complex(fields[label][k]) for k in ("E_V_s_m","H_A_s_m")])
                for label in ("signal","reference"))
    grids.append(grids[-1])
    intervals = []
    for axes in zip(*grids):
        lo,hi = axes[-1][[0,-1]]
        if any(x[0]>lo or x[-1]<hi or not np.all(np.diff(x)>0) for x in axes):
            raise ValueError("external port does not cover the full receiver")
        edges = np.unique(np.concatenate([x[(x>=lo)&(x<=hi)] for x in axes]))
        intervals.append((np.diff(edges)/pitch,[np.searchsorted(x,edges[:-1],side="right")-1 for x in axes]))
    (dx,ix),(dy,iy) = intervals
    for i,width in enumerate(dx):
        # QR rows carry the square root of relative area, common to E and H.
        scale = np.sqrt(width*dy)
        strip = []
        for f,x,y in zip(data,ix,iy):
            e,h = f[:,:,x[i],:][:,:,y]*scale
            strip.append(dict(E_V_s_m=_pairs(e),H_A_s_m=_pairs(h)))
        yield strip


def external(directory, *, line, plane, mixture, ports, rtol=1e-10):
    """Joint projection against finite, co-planar external fields with unequal pitches."""
    _,job,key = _open(directory)
    _check(job,line)
    if type(plane)!=int or not 0<=plane<len(job["planes"]) or not ports:
        raise ValueError("give a valid plane and external templates")
    for p in ports.values():
        if (p["wavelength_nm"]!=job["wavelengths_nm"][line] or
                p["index"]!=job["planes"][plane]["index"] or p["basis"]!=["x","y"]
                or p["phase"]!="exp(-iwt)" or not isinstance(p["source"],str) or not p["source"].strip()):
            raise ValueError("register port source, plane, frequency, phase and axes")
    def blocks():
        for region,(fields,) in stream(directory,lines=[line],plane=plane):
            yield from _overlay(region,job["pitch_nm"],ports,fields[mixture])
    return dict(_compress(blocks(),list(ports),job,rtol),key=key,line=line,plane=plane,mixture=mixture)


def _compress(blocks,names,job,rtol):
    import numpy as np
    from . import yee_stack, yee_modes, yee_current
    from .yee3d import MU, C
    r = None
    for data in blocks:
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
                       render=render, read=read, summary=summary, expose=expose, project=project, external=external, detect=detect, heat=heat, replay=replay)
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("action", choices=actions)
        parser.add_argument("directory")
        args = parser.parse_args()
        result = actions[args.action](args.directory, **json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
        if args.action=="replay" and not all(x["matches"] for x in result):
            sys.exit(1)
