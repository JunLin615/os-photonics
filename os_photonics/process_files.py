"""Freeze and complete batches of independent process-lot studies from local files."""
import argparse
import json
import sys

from . import archive
from .lot_files import _load


def write(destination, studies, *, source, previous=None, max_bytes=None, project=None):
    """Plan from descriptors or add only holdout and followup evidence to a trusted plan."""
    if max_bytes is not None and (type(max_bytes)!=int or max_bytes<=0):
        raise ValueError("give a positive per-study byte budget")

    def prepare(name, request):
        data = _load(request["descriptor"],max_bytes)
        if previous is None:
            if set(data)&{"plan_only","protocol_sha256"}:
                raise ValueError("the initial descriptor must contain only process_lots inputs")
            args = dict(data,plan_only=True)
        else:
            if "holdout" not in data or set(data)-{"holdout","followup"}:
                raise ValueError("supplement the frozen plan with holdout and optional followup only")
            saved = archive.read(previous,name)
            prior = saved["input"]
            if (prior.get("utility")!="process_lots" or not prior["arguments"].get("plan_only")
                    or saved["result"]["status"]!="awaiting_holdout"):
                raise ValueError("expected a pre-acquisition process study with retained models")
            args = dict(prior["arguments"],plan_only=False,protocol_sha256=saved["result"]["protocol_sha256"])
            args["raw_csv"] = dict(args["raw_csv"],**data)
        return dict(utility="process_lots",arguments=args)

    rows = (dict(id=name,request=dict(descriptor=str(path)),paths=[["status"],["protocol_sha256"]])
            for name,path in studies)
    return archive.write(destination,rows,source=source,project=project,prepare_request=prepare)


def receiver(filename, name, system):
    """Export one standalone table and its specified illumination without rerunning the study."""
    saved = archive.read(filename,name)
    if saved["input"].get("utility")!="process_lots":
        raise ValueError("expected a process_lots record")
    jobs = saved["input"]["arguments"].get("systems") or []
    for job,report in zip(jobs,saved["result"].get("systems",[])):
        if job["id"]==report["id"]==system and "table" in report:
            return dict(table=report["table"],rows=report.get("expanded_rows",job["rows"]))
    raise ValueError("no exported table for that system")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command",required=True)
    run = commands.add_parser("write")
    run.add_argument("destination")
    run.add_argument("--study",nargs=2,metavar=("ID","DESCRIPTOR"),action="append",required=True)
    run.add_argument("--source",required=True)
    run.add_argument("--previous")
    run.add_argument("--max-bytes",type=int)
    export = commands.add_parser("receiver")
    export.add_argument("filename")
    export.add_argument("name")
    export.add_argument("system")
    args = parser.parse_args()
    try:
        if args.command=="receiver":
            print(json.dumps(receiver(args.filename,args.name,args.system),allow_nan=False))
        else:
            manifest = write(args.destination,args.study,source=args.source,
                             previous=args.previous,max_bytes=args.max_bytes)
            for entry in manifest["entries"]:
                print(json.dumps(entry,allow_nan=False))
            sys.exit(int(any(not entry["ok"] for entry in manifest["entries"])))
    except (OSError,KeyError,ValueError) as exc:
        parser.error(str(exc))
