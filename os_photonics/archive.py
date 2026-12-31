"""Write once, inspect summaries and recover complete study records offline."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import sys
from zipfile import ZipFile, ZIP_DEFLATED

from . import session
from .study import engine, _utility


SCHEMA = "os-photonics/archive/1"


def _encode(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":")).encode()


def _select(result, path):
    if not isinstance(path, list) or not path:
        raise ValueError("expected a nonempty path")
    for key in path:
        if isinstance(result, dict) and type(key) is str and key in result:
            result = result[key]
        elif isinstance(result, list) and type(key) is int and 0 <= key < len(result):
            result = result[key]
        else:
            raise ValueError("missing result path")
    return result


def write(filename, rows, *, source):
    """Consume mappings or JSON lines. Return a manifest after closing the ZIP."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe source and applicability")
    entries = []
    manifest = dict(schema=SCHEMA, engine=engine(), source=source, entries=entries)
    seen = set()
    with ZipFile(filename, "x", compression=ZIP_DEFLATED) as out:
        with ExitStack() as stack:
            run = None
            for line, raw in enumerate(rows, 1):
                entry = dict(line=line, ok=False)
                entries.append(entry)
                try:
                    row = json.loads(raw) if isinstance(raw, str) else raw
                    if not isinstance(row, dict) or set(row) - {"id", "request", "paths"}:
                        raise ValueError("expected id, request and optional paths")
                    name = row.get("id")
                    if not isinstance(name, str) or not name.strip() or name in seen:
                        raise ValueError("expected unique nonempty string id")
                    seen.add(name)
                    entry["id"] = name
                    request = row.get("request")
                    paths = row.get("paths", [])
                    if not isinstance(request, dict) or not isinstance(paths, list):
                        raise ValueError("expected one request object and a list of paths")
                    _encode(row)
                    if "utility" in request:
                        try:
                            solved = _utility(request)
                        except Exception as exc:
                            # Preserve row isolation across optional numerical backends.
                            raise ValueError(f"{type(exc).__name__}: {exc}") from exc
                        entry["utility"] = request["utility"]
                    else:
                        if run is None:
                            run = stack.enter_context(session())
                        solved = run(request)
                    if not isinstance(solved, dict) or solved.get("kind") != "calculation":
                        raise ValueError("expected a physical calculation")
                except (ValueError, TypeError, OverflowError, FileNotFoundError) as exc:
                    entry["error"] = str(exc)
                    continue
                result = solved["result"]
                payload = _encode(dict(kind="calculation", input=request, result=result))
                out.writestr(f"{line}.json", payload)
                entry.update(task=request.get("task"), sha256=hashlib.sha256(payload).hexdigest(),
                             selected=[], ok=True)
                if isinstance(result, dict) and "status" in result:
                    entry["status"] = result["status"]
                for path in paths:
                    item = dict(path=path)
                    entry["selected"].append(item)
                    try:
                        item["value"] = _select(result, path)
                    except ValueError as exc:
                        item["error"] = str(exc)
                        entry["ok"] = False
        out.writestr("manifest.json", _encode(manifest))
    return manifest


def _manifest(archive):
    data = json.loads(archive.read("manifest.json"))
    if data.get("schema") != SCHEMA:
        raise ValueError("unknown archive schema")
    return data


def index(filename):
    """Read the compact manifest without starting any solver."""
    with ZipFile(filename) as archive:
        return _manifest(archive)


def read(filename, name):
    """Return a study/1 record, even if some summary paths were missing."""
    with ZipFile(filename) as archive:
        data = _manifest(archive)
        for line, entry in enumerate(data["entries"], 1):
            if entry.get("id") != name or name is None:
                continue
            if "sha256" not in entry:
                raise ValueError(entry["error"])
            payload = archive.read(f"{line}.json")
            if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
                raise ValueError("record digest mismatch")
            return dict(schema="os-photonics/study/1", source=data["source"],
                        engine=data["engine"], **json.loads(payload))
    raise KeyError(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("run", "index", "read"):
        sub = commands.add_parser(command)
        sub.add_argument("filename")
        if command == "run":
            sub.add_argument("--source", required=True)
        elif command == "read":
            sub.add_argument("id")
    args = parser.parse_args()
    if args.command == "run":
        data = write(args.filename, sys.stdin, source=args.source)
    elif args.command == "index":
        data = index(args.filename)
    else:
        data = read(args.filename, args.id)
    print(json.dumps(data, allow_nan=False))
    return int(args.command == "run" and any(not e["ok"] for e in data["entries"]))


if __name__ == "__main__":
    sys.exit(main())
