"""Freeze and complete batches of independent process-lot studies from local files."""
import argparse
import json
import sys

from . import archive
from .lot_files import _load


def _prepare(name,descriptor,max_bytes,previous):
    data = _load(descriptor,max_bytes)
    if previous is None:
        if set(data)&{"plan_only","protocol_sha256"}:
            raise ValueError("the initial descriptor must contain only process_lots inputs")
        return dict(data,plan_only=True)
    if "holdout" not in data or set(data)-{"holdout","followup"}:
        raise ValueError("supplement the frozen plan with holdout and optional followup only")
    saved = archive.read(previous,name)
    prior = saved["input"]
    if (prior.get("utility")!="process_lots" or not prior["arguments"].get("plan_only")
            or saved["result"]["status"]!="awaiting_holdout"):
        raise ValueError("expected a pre-acquisition process study with retained models")
    args = dict(prior["arguments"],plan_only=False,protocol_sha256=saved["result"]["protocol_sha256"])
    args["raw_csv"] = dict(args["raw_csv"],**data)
    return args


def _estimate(args):
    """Match processcover's work guard without materializing sample products."""
    from collections import Counter
    import csv
    from .process_protocol import _file

    def units(job,file,export=False):
        bins = Counter()
        if file is not None:
            rows,_ = _file(file,"profile,wavelength_nm,weight,relative_response",optional_angle=True)
            bins.update(row["profile"] for line,row in rows)
        boxes = job.get("max_boxes",1023)
        if type(boxes)!=int or boxes<=0:
            raise ValueError("expected positive integer max_boxes")
        costs = {d["id"]:1+len(d["axes"]) for d in job["stacks"]}
        work = 0
        for row in job["rows"]:
            count = bins[row["profile"]] if "profile" in row else 1
            if not count:
                raise ValueError("unknown profile")
            work += costs[row["device"]]*len(row["samples"])*count
        return work*boxes*(2 if export else 1)

    try:
        raw = args["raw_csv"]
        variants = raw.get("profile_set",raw.get("profile_mix"))
        files = variants.values() if variants is not None else [raw.get("profiles")]
        models = len(args["models"])
        lots = models*len(args["lots"])*sum(units(args["job"],f) for f in files)
        systems = models*sum(units(s,s.get("profiles"),s.get("export_table"))
                             for s in args.get("systems") or [])
        return dict(lots=lots,systems=systems,total=lots+systems)
    except (csv.Error,AttributeError,TypeError,KeyError) as exc:
        raise ValueError(f"invalid process descriptor: {exc}") from exc


def _limits(**limits):
    for key,value in limits.items():
        if value is not None and (type(value)!=int or value<=0):
            raise ValueError(f"give a positive integer {key}")


def estimate(descriptor, *, name=None, previous=None, max_bytes=None):
    """Upper bound on optical work for one study, without Node or a solve."""
    _limits(max_bytes=max_bytes)
    return _estimate(_prepare(name,descriptor,max_bytes,previous))


def write(destination, studies, *, source, previous=None, max_bytes=None, project=None,
          max_work=None, batch_work=None):
    """Reserve optical work in descriptor order before launching each study."""
    _limits(max_bytes=max_bytes,max_work=max_work,batch_work=batch_work)
    remaining = batch_work

    def prepare(name, request):
        nonlocal remaining
        args = _prepare(name,request["descriptor"],max_bytes,previous)
        if max_work is not None or remaining is not None:
            work = _estimate(args)["total"]
            if max_work is not None and work>max_work:
                raise ValueError(f"optical work {work} exceeds max_work {max_work}")
            if remaining is not None:
                if work>remaining:
                    raise ValueError(f"optical work {work} exceeds remaining batch_work {remaining}")
                remaining -= work
        return dict(utility="process_lots",arguments=args)

    rows = (dict(id=name,request=dict(descriptor=str(path)),paths=[["status"],["protocol_sha256"]])
            for name,path in studies)
    return archive.write(destination,rows,source=source,project=project,prepare_request=prepare)


def receiver(filename, name, system, *, conditioning=None):
    """Export one standalone table and its specified illumination without rerunning the study."""
    saved = archive.read(filename,name)
    if saved["input"].get("utility")!="process_lots":
        raise ValueError("expected a process_lots record")
    jobs = saved["input"]["arguments"].get("systems") or []
    result = saved["result"]
    if conditioning is not None:
        from .process_lots import posterior
        result = posterior(result,stage=conditioning)
    for job,report in zip(jobs,result.get("systems",[])):
        if job["id"]==report["id"]==system and "table" in report:
            return dict(table=report["table"],rows=report.get("expanded_rows",job["rows"]))
    raise ValueError("no exported table for that system")


def remeasure(filename,name,queries,*,stage="joint",lp_limits=None,windows=None):
    """Predict new or repeated counts on archived lots without the optics backend."""
    from .process_drift import LPBudget, remeasure as project, _number, _pair, _valid, ProfileMix
    from .process_lots import _acquire, posterior
    from .process_protocol import followup

    saved = archive.read(filename,name)
    args = saved["input"].get("arguments",{})
    if saved["input"].get("utility")!="process_lots" or not args.get("process_regions"):
        raise ValueError("use a completed process_regions archive")
    view = posterior(saved["result"],stage=stage)
    raw = dict(args["raw_csv"])
    follow = raw.pop("followup",None)
    mixture = (ProfileMix(raw.pop("profile_mix"),raw.pop("profile_times_s",None))
               if "profile_mix" in raw else None)
    raw.pop("profiles",None)
    raw.pop("profile_set",None)
    lots,meters,evidence,repeats,standards = _acquire(
        raw,args["lots"],args["shared_instruments"],args.get("transfer_standards",()))
    if follow and stage=="joint":
        followup(follow,args["count_options"],lots,evidence,repeats)
    ids = {lot["id"] for lot in lots}
    rows = {row["id"] for row in args["job"]["rows"] if row["role"]!="target"}
    instruments = {meter["id"] for meter in meters}
    if not isinstance(queries,list) or not queries:
        raise ValueError("supply a nonempty list of queries")
    for q in queries:
        if (not isinstance(q,dict) or set(q)!={"lot","row","instrument","time_s"}
                or q["lot"] not in ids or q["row"] not in rows or q["instrument"] not in instruments):
            raise ValueError("use a declared lot, measurement row, shared instrument and time_s")
        _number(q["time_s"])
    if windows is not None:
        by_id = {m["id"]:m for m in meters}
        if not isinstance(windows,list) or len(windows)!=len(queries) or all(w is None for w in windows):
            raise ValueError("align windows to queries and constrain at least one expected count")
        for q,w in zip(queries,windows):
            if w is not None:
                if not isinstance(w,list) or not _valid(by_id[q["instrument"]],q):
                    raise ValueError("constrain expected counts only inside valid_s with [low,high]")
                _pair(w)
                if mixture:
                    mixture.at(_number(q["time_s"]))
    lp = LPBudget(lp_limits) if lp_limits is not None else None
    results,excluded = [],[]
    for case in view.get("process_regions",[]):
        for i,region in enumerate(case["regions"]):
            predictions = project(meters,lots,repeats,standards,region,queries,mixture,lp,windows)
            ref = dict(model=case["model"],profile=case["profile"],region=i,
                       status=region["status"],coarse=region["coarse"])
            if predictions is None:
                excluded.append(ref)
            else:
                results.append(dict(ref,predictions=predictions))
    combined = []
    for i,q in enumerate(queries):
        spans = [r["predictions"][i]["counts"] for r in results]
        if not spans and excluded:
            combined.append(dict(q,counts=None,reason="incompatible_windows"))
        elif not spans or not all(spans):
            combined.append(dict(q,counts=None,reason=results[0]["predictions"][i]["reason"] if spans else "no_region"))
        else:
            combined.append(dict(q,counts=[min(a for a,b in spans),max(b for a,b in spans)]))
    extra = {}
    if windows is not None:
        extra["joint"] = dict(windows=windows,excluded_regions=excluded,
                              status="possible" if results else "excluded" if excluded else "no_region")
    return dict(**extra,status=view["status"],conditioning=view["conditioning"],regions=results,
                predictions=combined,**(dict(lp_usage=lp.used) if lp else {}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command",required=True)
    run = commands.add_parser("write")
    run.add_argument("destination")
    run.add_argument("--study",nargs=2,metavar=("ID","DESCRIPTOR"),action="append",required=True)
    run.add_argument("--source",required=True)
    run.add_argument("--previous")
    run.add_argument("--max-bytes",type=int)
    run.add_argument("--max-work",type=int)
    run.add_argument("--batch-work",type=int)
    preflight = commands.add_parser("estimate")
    preflight.add_argument("descriptor")
    preflight.add_argument("--name")
    preflight.add_argument("--previous")
    preflight.add_argument("--max-bytes",type=int)
    export = commands.add_parser("receiver")
    export.add_argument("filename")
    export.add_argument("name")
    export.add_argument("system")
    export.add_argument("--conditioning",choices=("joint","before_followup"))
    predict = commands.add_parser("remeasure")
    predict.add_argument("filename")
    predict.add_argument("name")
    predict.add_argument("--stage",choices=("joint","before_followup"),default="joint")
    args = parser.parse_args()
    try:
        if args.command=="estimate":
            print(json.dumps(estimate(args.descriptor,name=args.name,previous=args.previous,max_bytes=args.max_bytes)))
        elif args.command=="remeasure":
            print(json.dumps(remeasure(args.filename,args.name,stage=args.stage,**json.load(sys.stdin)),
                             allow_nan=False))
        elif args.command=="receiver":
            print(json.dumps(receiver(args.filename,args.name,args.system,conditioning=args.conditioning),allow_nan=False))
        else:
            manifest = write(args.destination,args.study,source=args.source,
                             previous=args.previous,max_bytes=args.max_bytes,
                             max_work=args.max_work,batch_work=args.batch_work)
            for entry in manifest["entries"]:
                print(json.dumps(entry,allow_nan=False))
            sys.exit(int(any(not entry["ok"] for entry in manifest["entries"])))
    except (OSError,KeyError,ValueError) as exc:
        parser.error(str(exc))
