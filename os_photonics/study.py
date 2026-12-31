"""Portable offline study records. Inputs are data, never executable code."""
import argparse
import hashlib
import json
import shutil
from importlib import import_module, metadata
import math
import platform
import subprocess
import sys
from pathlib import Path

from . import solve


def engine():
    root = Path(__file__).parent
    files = sorted([*root.glob("*.cjs"), *root.glob("*.py")])
    digests = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    packages = {}
    for name in ("numpy", "scipy", "python-flint"):
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = None
    return dict(packages=packages, files_sha256=digests, python=platform.python_version(),
                node=subprocess.check_output(["node", "--version"], text=True).strip() if shutil.which("node") else None,
                machine=platform.machine(), system=platform.system())


def _utility(request):
    """Only installed guide entries are eligible for Python study calls."""
    from .utilities import guide
    name = request.get("utility")
    if (set(request) != {"utility", "arguments"} or not isinstance(name, str)
            or not isinstance(request["arguments"], dict)):
        raise ValueError("expected utility name and arguments object")
    entry = guide().get(name)
    if not entry:
        raise ValueError("unknown Python utility")
    function = getattr(import_module(entry["module"]), entry["function"])
    arguments = json.loads(json.dumps(request["arguments"], allow_nan=False))
    result = function(**arguments)
    return dict(kind="calculation", input=request,
                result=json.loads(json.dumps(result, allow_nan=False)))


def record(request, *, source):
    """Capture one successful solve with portable provenance."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe source and applicability")
    if not isinstance(request, dict) or request.get("task") in ("examples", "catalog", "capabilities"):
        raise ValueError("supply one physical calculation")
    if request.get("task") == "select" and request.get("echo") is False:
        raise ValueError("study records need the input, enable echo or save a separate selection")
    solved = _utility(request) if "utility" in request else solve(request)
    if solved["kind"] == "selection":
        # The compact response echoes only the nested physical request.
        # Keep paths and id as part of the replayable input.
        solved = dict(kind="calculation", input=request,
                      result={k: v for k, v in solved.items() if k != "input"})
    return dict(schema="os-photonics/study/1", source=source, engine=engine(), **solved)


def replay(saved, *, atol, rtol, tolerances=None):
    """Compare physical results and diagnostics, ignoring dictionary order."""
    if saved.get("schema") != "os-photonics/study/1" or saved.get("kind") != "calculation":
        raise ValueError("unsupported study")
    if not all(type(v) in (float, int) and 0 <= v < math.inf for v in (atol, rtol)):
        raise ValueError("specify finite nonnegative tolerances")
    overrides = {}
    if tolerances is not None:
        if not isinstance(tolerances, list):
            raise ValueError("expected a list of per-path tolerances")
        for rule in tolerances:
            if not isinstance(rule, dict) or set(rule) != {"path", "atol", "rtol"}:
                raise ValueError("each tolerance needs path, atol and rtol")
            path = rule["path"]
            if (not isinstance(path, list) or not all(
                    type(k) is str or (type(k) is int and k >= 0) for k in path)):
                raise ValueError("invalid tolerance path")
            limits = rule["atol"], rule["rtol"]
            if not all(type(v) in (float, int) and 0 <= v < math.inf for v in limits):
                raise ValueError("invalid tolerance")
            if tuple(path) in overrides:
                raise ValueError("duplicate tolerance path")
            node = saved["result"]
            for k in path:
                if isinstance(node, dict) and type(k) is str and k in node:
                    node = node[k]
                elif isinstance(node, list) and type(k) is int and k < len(node):
                    node = node[k]
                else:
                    raise ValueError(f"unknown tolerance path {path}")
            if type(node) not in (float, int):
                raise ValueError("tolerance path must identify a saved number")
            overrides[tuple(path)] = limits
    current = record(saved["input"], source=saved["source"])
    changed = sorted(key for key, v in current["engine"].items() if saved["engine"].get(key) != v)
    report = dict(matches=True, changed_engine_fields=changed, engine=current["engine"],
                  atol=atol, rtol=rtol, compared_numbers=0, mismatches=0, first_differences=[])

    if overrides:
        report["tolerances"] = tolerances
        report["observables"] = []

    def compare(a, b, path):
        if type(a) in (float, int) and type(b) in (float, int):
            report["compared_numbers"] += 1
            if not math.isfinite(a) or not math.isfinite(b):
                raise ValueError("nonfinite study value")
            absolute, relative = overrides.get(tuple(path), (atol, rtol))
            passed = math.isclose(a, b, abs_tol=absolute, rel_tol=relative)
            if tuple(path) in overrides:
                delta = b-a
                report["observables"].append(dict(path=path, previous=a, current=b, matches=passed,
                    delta=delta if math.isfinite(delta) else None))
            if passed:
                return
            detail = dict(previous=a, current=b, atol=absolute, rtol=relative)
        elif isinstance(a, dict) and isinstance(b, dict):
            for key in sorted(a.keys() | b.keys()):
                if key not in a or key not in b:
                    difference(path + [key], dict(change="added" if key in b else "removed"))
                else:
                    compare(a[key], b[key], path + [key])
            return
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                difference(path, dict(previous_length=len(a), current_length=len(b)))
            for i, (x, y) in enumerate(zip(a, b)):
                compare(x, y, path + [i])
            return
        elif type(a) is type(b) and a == b:
            return
        else:
            detail = dict(change="type or nonnumeric value")
        difference(path, detail)

    def difference(path, detail):
        report["matches"] = False
        report["mismatches"] += 1
        if len(report["first_differences"]) < 10:
            report["first_differences"].append(dict(path=path, **detail))

    compare(saved["result"], current["result"], [])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    commands.add_parser("record").add_argument("--source", required=True)
    repeat = commands.add_parser("replay")
    repeat.add_argument("--atol", type=float, required=True)
    repeat.add_argument("--rtol", type=float, required=True)
    repeat.add_argument("--tolerances", type=Path, help="per-result-path JSON tolerance list")
    args = parser.parse_args()
    try:
        data = json.load(sys.stdin)
        if args.mode == "record":
            result = record(data, source=args.source)
        else:
            rules = None
            if args.tolerances is not None:
                rules = json.loads(args.tolerances.read_text(encoding="utf-8"))
                if not isinstance(rules, list):
                    raise ValueError("expected a JSON list")
            result = replay(data, atol=args.atol, rtol=args.rtol, tolerances=rules)
        print(json.dumps(result, allow_nan=False))
        if args.mode == "replay" and not result["matches"]:
            sys.exit(1)
    except (LookupError, TypeError, ValueError, ArithmeticError, ImportError, RuntimeError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
