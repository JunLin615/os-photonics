"""Compose selected installed operations using JSON data links, without eval."""
from importlib import import_module
import json
import sys

_OPERATIONS = {
    "kernel": ("vectorchannel",),
    "port_receiver": ("feedback", "solve"),
    "film_tensor": ("solve", "transfer", "current_range"),
    "film_instrument": ("propagate", "read", "calibrate", "compare"),
    "film_screen": ("records", "screen"),
    "patch_table": ("reduce", "read", "receive", "expose"),
    "space_guide": ("frames", "heat", "solve"),
    "space_bend": ("solve", "path"),
    "space_grid": ("project", "partition"),
    "port_load": ("thermal", "validate", "trace", "optics"),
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


def solve(*, steps, outputs=None):
    """Execute ordered calls. Completion describes execution only, never acceptance."""
    if not isinstance(steps,list) or not steps:
        raise ValueError("expected a nonempty step list")
    saved = {}
    for step in steps:
        name, op = step["id"], step["call"]
        if not isinstance(name,str) or not name.strip() or name in saved or op not in catalog():
            raise ValueError("require distinct step names and listed operations")
        module, function = op.split(".")
        args = _copy(_expand(step["arguments"], saved))
        if module == "yee3d" and function == "train" and set(args).intersection(
                ("resume","output","plane_stream","stop_at")):
            raise ValueError("use the Python train API for binary streams")
        if module == "kernel":
            from . import solve as kernel
            saved[name] = kernel(dict(args, task=function))["result"]
            continue
        try:
            call = getattr(import_module("."+module, __package__), function)
            saved[name] = _copy(call(**args))
        except ModuleNotFoundError as exc:
            if (exc.name or "").split(".")[0] not in {
                    "numpy", "scipy", "os_optics", "os_physics"}:
                raise
            return dict(status="missing_dependency", dependency=exc.name,
                        step=name, executed=list(saved))
    return dict(status="completed", executed=list(saved),
                results=saved if outputs is None else _expand(outputs,saved))


if __name__ == "__main__":
    if sys.argv[1:] == ["--list"]:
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
