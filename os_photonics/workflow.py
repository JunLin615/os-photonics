"""Compose selected installed operations using JSON data links, without eval."""
from importlib import import_module
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import nullcontext

_OPERATIONS = {
    "kernel": ("vectorchannel",),
    "port_receiver": ("feedback", "solve"),
    "film_tensor": ("solve", "transfer", "current_range"),
    "film_instrument": ("propagate", "read", "calibrate", "compare"),
    "film_screen": ("records", "screen"),
    "supplier_phase": ("records", "register", "receive"),
    "patch_table": ("reduce", "read", "receive", "expose"),
    "space_guide": ("frames", "heat", "solve"),
    "space_bend": ("solve", "path"),
    "space_grid": ("project", "partition"),
    "port_load": ("thermal", "validate", "trace", "optics"),
    "yee_modes": ("receive", "transfer"),
    "yee_geometry": ("build", "spectrum"),
    "yee_frequency": ("solve",),
    "space_link": ("propagate", "path"),
    "yee3d": ("sheet_drives", "solve", "train", "directions", "probe_spectrum"),
}


def catalog():
    """List supported operations without importing optional dependencies."""
    return [m+"."+f for m, names in _OPERATIONS.items() for f in names]


def _expand(value, saved):
    if isinstance(value, list):
        return [_expand(v,saved) for v in value]
    if not isinstance(value, dict):
        return value
    if set(value) != {"$result"}:
        return {k:_expand(v,saved) for k,v in value.items()}
    path = value["$result"]
    if not isinstance(path,list) or not path:
        raise ValueError("use a nonempty result path")
    target = saved
    for key in path:
        if isinstance(target,dict) and isinstance(key,str) and key in target:
            target = target[key]
        elif isinstance(target,list) and type(key) is int and 0 <= key < len(target):
            target = target[key]
        else:
            raise ValueError(f"missing result path {path}")
    return target


def _copy(data):
    return json.loads(json.dumps(data, allow_nan=False))


def _references(value):
    if isinstance(value, dict):
        if set(value) == {"$result"}:
            path = value["$result"]
            if not isinstance(path, list) or not path or not isinstance(path[0], str):
                raise ValueError("invalid result path")
            yield path[0]
            return
        value = value.values()
    elif not isinstance(value, list):
        return
    for child in value:
        yield from _references(child)


def solve(*, steps, outputs=None, spool_bytes=None):
    """Execute ordered calls. Completion describes execution only, never acceptance."""
    if not isinstance(steps,list) or not steps:
        raise ValueError("expected a nonempty step list")
    if spool_bytes is not None and (type(spool_bytes) is not int or spool_bytes < 0):
        raise ValueError("expected nonnegative spool_bytes")
    last = {}
    names = []
    for i, step in enumerate(steps):
        name = step["id"]
        if not isinstance(name,str) or not name.strip() or name in last or step["call"] not in catalog():
            raise ValueError("require distinct step names and listed operations")
        for ref in _references(step["arguments"]):
            if ref not in last:
                raise ValueError(f"missing prior step {ref}")
            last[ref] = i
        names.append(name)
        last[name] = i
    for ref in names if outputs is None else _references(outputs):
        if ref not in last:
            raise ValueError(f"missing output {ref}")
        last[ref] = len(names)

    with TemporaryDirectory() if spool_bytes is not None else nullcontext() as directory:
        saved = {}
        size = peak = 0

        def expand(template):
            refs = dict.fromkeys(_references(template))
            for key in refs:
                if directory:
                    with saved[key].open(encoding="ascii") as stream:
                        refs[key] = json.load(stream)
                else:
                    refs[key] = saved[key]
            return _expand(template, refs)

        for i, (name, step) in enumerate(zip(names, steps)):
            args = _copy(expand(step["arguments"]))
            for key in list(saved):
                if last[key] == i:
                    old = saved.pop(key)
                    if directory:
                        size -= old.stat().st_size
                        old.unlink()
                    del old
            try:
                value = _invoke(step["call"], args)
            except ModuleNotFoundError as exc:
                if (exc.name or "").split(".")[0] not in {
                        "numpy", "scipy", "os_optics", "os_physics"}:
                    raise
                return dict(status="missing_dependency", dependency=exc.name,
                            step=name, executed=names[:i])
            del args
            if directory and last[name] > i:
                path = Path(directory) / str(i)
                with path.open("wb") as stream:
                    for chunk in json.JSONEncoder(allow_nan=False).iterencode(value):
                        size += len(chunk)
                        if size > spool_bytes:
                            raise ValueError(f"spool_bytes exceeded at {name}")
                        stream.write(chunk.encode("ascii"))
                peak = max(size, peak)
                saved[name] = path
            else:
                data = _copy(value)
                if last[name] > i:
                    saved[name] = data
                del data
            del value
        template = outputs if outputs is not None else {n:{"$result":[n]} for n in names}
        result = dict(status="completed", executed=names, results=expand(template))
        if directory:
            result["peak_spool_bytes"] = peak
        return result


def _invoke(operation, args):
    module, function = operation.split(".")
    if module == "yee3d" and function == "train" and set(args).intersection(
            ("resume","output","plane_stream","stop_at")):
        raise ValueError("use the Python train API for binary streams")
    if module == "kernel":
        from . import solve as kernel
        return kernel(dict(args, task=function))["result"]

    call = getattr(import_module("."+module, __package__), function)
    return call(**args)


def pulse_example(*, frequency=False):
    """Synthetic cavity and blank, projected on the same vacuum plane."""
    def ref(*path):
        return {"$result": list(path)}

    grid = dict(shape=[5,6,8], pitch_nm=50)
    waves = [550,600]
    material = dict(source="synthetic", valid_nm=[500,650], epsilon_r=2., sigma_S_m=10.)
    solid = dict(kind="ellipsoid", material="glass", center_nm=[125,150,175],
                 size_nm=[120,130,80])
    geom = dict(grid, materials=dict(glass=material), regions=[solid], samples=3)
    steps = [dict(id="part", call="yee_geometry.build", arguments=geom),
             dict(id="dispersion", call="yee_geometry.spectrum",
                  arguments=dict(geometry=ref("part"), wavelengths_nm=waves))]
    x = [[[1,0]]*6]*5
    y = [[[0,0]]*6]*5
    modes = {key:dict(plane=0, direction="forward", E=fields)
             for key, fields in [("x",[x,y]), ("y",[y,x])]}
    for arm, cells in [("blank",[]), ("sample",ref("part","cells"))]:
        args = dict(grid, source="synthetic", steps=20, courant=.45, cells=cells,
                    probes=[], drives=[dict(axis="x", ijk=[2,3,1], J_A_m2=[1e12]+[0]*19)],
                    plane_readout=dict(planes=[dict(axis="z",index=5)], wavelengths_nm=waves))
        steps.append(dict(id=arm, call="yee3d.solve", arguments=args))
        steps.append(dict(id=arm+"_modes", call="yee_modes.receive", arguments=dict(
            maps=ref(arm,"plane_spectrum","gates",0), index=1., modes=modes)))
    steps.append(dict(id="ratio", call="yee_modes.transfer", arguments=dict(
        signal=ref("sample_modes"), reference=ref("blank_modes"), incident="x")))
    if frequency:
        steps.append(dict(id="open", call="yee_frequency.solve", arguments=dict(
            geometry=ref("part"), wavelengths_nm=[450]+waves, axis="z", index=5,
            modes=modes, incident="x", source="synthetic", nodes=12, pulse=ref("ratio"))))
        return dict(steps=steps, spool_bytes=1000000, outputs=ref("open"))
    return dict(steps=steps, spool_bytes=1000000, outputs=dict(
        volume=ref("part","volume_nm3"), material=ref("dispersion"), ratio=ref("ratio")))


if __name__ == "__main__":
    if sys.argv[1:] == ["--pulse-example"]:
        print(json.dumps(pulse_example()))
    elif sys.argv[1:] == ["--frequency-example"]:
        print(json.dumps(pulse_example(frequency=True)))
    elif sys.argv[1:] == ["--list"]:
        print(json.dumps(catalog()))
    elif sys.argv[1:] == ["--jsonl"]:
        for line, raw in enumerate(sys.stdin, 1):
            try:
                record = dict(line=line, ok=True, result=solve(**json.loads(raw)))
            except Exception as exc:
                record = dict(line=line, ok=False, error=type(exc).__name__, message=str(exc))
            print(json.dumps(record,allow_nan=False),flush=True)
    else:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
