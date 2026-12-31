"""Write once, inspect summaries and recover complete study records offline."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import sys
from zipfile import ZipFile, ZIP_DEFLATED

from . import session
from .project import capture, compare
from .study import engine, _utility, replay as replay_study


SCHEMA = "os-photonics/archive/1"
SHARED = "os-photonics/archive/2"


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


def write(filename, rows, *, source, project=None, share_paths=False, prepare_request=None):
    """Consume mappings or JSON lines. Return a manifest after closing the ZIP."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe source and applicability")
    entries = []
    if type(share_paths) is not bool:
        raise ValueError("share_paths must be boolean")
    stored = set()
    manifest = dict(schema=SHARED if share_paths else SCHEMA, engine=engine(), source=source, entries=entries)
    if project is not None:
        manifest["project"] = capture(**project)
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
                    if prepare_request is not None:
                        try:
                            request = prepare_request(name, request)
                        except (OSError, KeyError, RuntimeError) as exc:
                            raise ValueError(str(exc)) from exc
                        _encode(request)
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
                if share_paths and request.get("utility") == "aperture_tiles":
                    args = request["arguments"]
                    boundary = _encode(args["path"])
                    digest = hashlib.sha256(boundary).hexdigest()
                    if digest not in stored:
                        out.writestr(f"paths/{digest}.json", boundary)
                        stored.add(digest)
                    entry["path_sha256"] = digest
                    request = dict(request, arguments=dict(args, path={"sha256":digest}))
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
    if data.get("schema") not in (SCHEMA, SHARED):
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
            return _record(archive, data, line, entry)
    raise KeyError(name)


def _record(archive, data, line, entry):
    if "sha256" not in entry:
        raise ValueError(entry["error"])
    payload = archive.read(f"{line}.json")
    if hashlib.sha256(payload).hexdigest() != entry["sha256"]:
        raise ValueError("record digest mismatch")
    record = json.loads(payload)
    if data["schema"] == SHARED and entry.get("utility") == "aperture_tiles":
        args = record["input"]["arguments"]
        digest = entry["path_sha256"]
        if args["path"] != {"sha256":digest}:
            raise ValueError("boundary reference mismatch")
        boundary = archive.read(f"paths/{digest}.json")
        if hashlib.sha256(boundary).hexdigest() != digest:
            raise ValueError("boundary digest mismatch")
        args["path"] = json.loads(boundary)
    return dict(schema="os-photonics/study/1", source=data["source"],
                engine=data["engine"], **record)


def _bytes(archive,line,entry):
    if "sha256" not in entry:
        return 0
    size = archive.getinfo(f"{line}.json").file_size
    if "path_sha256" in entry:
        size += archive.getinfo("paths/"+entry["path_sha256"]+".json").file_size
    return size


def plan(filename, *, max_bytes, max_rows):
    """Partition trusted archives by uncompressed read volume, without opening records."""
    if any(type(x)!=int or x<=0 for x in (max_bytes,max_rows)):
        raise ValueError("positive byte and row limits required")
    with ZipFile(filename) as archive:
        manifest = archive.getinfo("manifest.json").file_size
        if manifest>max_bytes:
            return dict(status="unresolved",manifest_bytes=manifest,reason="manifest",batches=[])
        data = _manifest(archive)
        digest = hashlib.sha256(_encode(data)).hexdigest()
        batches,blocked = [],[]
        current = None
        for line,e in enumerate(data["entries"],1):
            try:
                size = _bytes(archive,line,e)
            except KeyError as exc:
                blocked.append(dict(line=line,reason=str(exc)))
                current = None
                continue
            if manifest+size>max_bytes:
                blocked.append(dict(line=line,reason="max_bytes",required_bytes=manifest+size))
                current = None
                continue
            if (current is None or current["bytes"]+size>max_bytes
                    or line-current["first"]>=max_rows):
                current = dict(first=line,last=line,bytes=manifest,manifest_sha256=digest)
                batches.append(current)
            current["last"] = line
            current["bytes"] += size
        return dict(status="partial" if blocked else "planned",manifest_bytes=manifest,
                    batches=batches,blocked=blocked,rows=len(data["entries"]))


def _check_batch(archive,batch):
    if (set(batch)!={"first","last","bytes","manifest_sha256"}
            or any(type(batch[k])!=int or batch[k]<1 for k in ("first","last","bytes"))
            or batch["first"]>batch["last"]):
        raise ValueError("invalid replay batch")
    size = archive.getinfo("manifest.json").file_size
    if size>batch["bytes"]:
        raise ValueError("manifest exceeds batch")
    data = _manifest(archive)
    if (batch["last"]>len(data["entries"])
            or hashlib.sha256(_encode(data)).hexdigest()!=batch["manifest_sha256"]):
        raise ValueError("batch belongs to a different manifest")
    for line in range(batch["first"],batch["last"]+1):
        size += _bytes(archive,line,data["entries"][line-1])
    if size!=batch["bytes"]:
        raise ValueError("batch byte count changed")
    return data


def replay(filename, *, atol, rtol, tolerances=None, batch=None):
    """Yield a compact comparison per manifest row. Tolerance lists keyed by case ID."""
    if not all(type(v) in (float, int) and 0 <= v < float("inf") for v in (atol, rtol)):
        raise ValueError("specify finite nonnegative tolerances")
    rules = {} if tolerances is None else tolerances
    with ZipFile(filename) as archive:
        data = _manifest(archive) if batch is None else _check_batch(archive,batch)
        ids = {e["id"] for e in data["entries"] if "sha256" in e}
        if not isinstance(rules, dict) or rules.keys() - ids or any(
                not isinstance(group, list) for group in rules.values()):
            raise ValueError("tolerances require saved IDs and lists of path rules")
        for line, entry in enumerate(data["entries"], 1):
            if batch is not None and not batch["first"]<=line<=batch["last"]:
                continue
            item = dict(line=line, id=entry.get("id"), original_ok=entry["ok"],
                        saved_status=entry.get("status"), ok=False)
            if "sha256" not in entry:
                item.update(outcome="no_record", error=entry["error"])
            else:
                try:
                    saved = _record(archive, data, line, entry)
                    report = replay_study(saved, atol=atol, rtol=rtol, tolerances=rules.get(entry["id"]))
                    del report["engine"]
                    item.update(outcome="match" if report["matches"] else "mismatch",
                                ok=entry["ok"] and report["matches"], **report)
                except Exception as exc:
                    # A damaged member or missing optional solver must not hide later rows.
                    item.update(outcome="error", error=f"{type(exc).__name__}: {exc}")
            yield item



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("run", "index", "read", "replay", "environment", "plan"):
        sub = commands.add_parser(command)
        sub.add_argument("filename")
        if command == "run":
            sub.add_argument("--source", required=True)
            sub.add_argument("--project", type=argparse.FileType("r", encoding="utf8"))
        elif command == "read":
            sub.add_argument("id")
        elif command == "plan":
            sub.add_argument("--max-bytes", type=int, required=True)
            sub.add_argument("--max-rows", type=int, required=True)
        elif command == "replay":
            sub.add_argument("--batch", type=json.loads)
            sub.add_argument("--atol", type=float, required=True)
            sub.add_argument("--rtol", type=float, required=True)
            sub.add_argument("--tolerances", type=argparse.FileType("r", encoding="utf8"))
    args = parser.parse_args()
    if args.command == "plan":
        result = plan(args.filename,max_bytes=args.max_bytes,max_rows=args.max_rows)
        print(json.dumps(result,allow_nan=False))
        return int(result["status"]!="planned")
    if args.command == "replay":
        failed = False
        rules = json.load(args.tolerances) if args.tolerances else None
        for item in replay(args.filename, atol=args.atol, rtol=args.rtol, tolerances=rules,batch=args.batch):
            print(json.dumps(item, allow_nan=False), flush=True)
            failed |= not item["ok"]
        return int(failed)
    if args.command == "run":
        data = write(args.filename, sys.stdin, source=args.source,
                     project=json.load(args.project) if args.project else None)
    elif args.command == "environment":
        data = compare(index(args.filename))
        print(json.dumps(data, allow_nan=False))
        return int(data["status"] != "same")
    elif args.command == "index":
        data = index(args.filename)
    else:
        data = read(args.filename, args.id)
    print(json.dumps(data, allow_nan=False))
    return int(args.command == "run" and any(not e["ok"] for e in data["entries"]))


if __name__ == "__main__":
    sys.exit(main())
