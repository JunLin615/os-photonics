"""Freeze and complete batches of independent process-lot studies from local files."""
import argparse
import json
import sys

from . import archive
from .lot_files import _load


def peak_rss():
    """Kernel high-water marks for this process and the largest waited child."""
    if sys.platform not in ("linux","darwin"):
        raise OSError("peak RSS reporting requires Linux or macOS")
    import resource
    scale = 1024 if sys.platform=="linux" else 1
    return dict(platform=sys.platform,
                self_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*scale,
                largest_child_peak_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*scale)


def _tree_sample():
    """Approximate one contemporaneous sum using Linux stat fields 4 and 24."""
    import os
    root = os.getpid()
    children, rss = {}, {}
    for name in os.listdir("/proc"):
        if not name.isdecimal():
            continue
        try:
            with open("/proc/"+name+"/stat","rb") as source:
                fields = source.read().rsplit(b")",1)[1].split()
            pid = int(name)
            rss[pid] = int(fields[21])
            children.setdefault(int(fields[1]),[]).append(pid)
        except (OSError,IndexError,ValueError):
            continue  # Exited or inaccessible during this scan.
    if root not in rss:
        raise OSError("cannot sample current process in /proc")
    seen = set()
    pending = [root]
    while pending:
        pid = pending.pop()
        if pid not in seen:
            seen.add(pid)
            pending.extend(children.get(pid,[]))
    return sum(rss[pid] for pid in seen)*os.sysconf("SC_PAGE_SIZE"),len(seen)


def sample_tree(interval_ms):
    """Start Linux RSS sampling. Call the returned function to stop and report."""
    from threading import Event,Thread
    if sys.platform!="linux":
        raise OSError("tree sampling requires Linux procfs")
    if type(interval_ms) is not int or not 1<=interval_ms<=60000:
        raise ValueError("give an integer tree interval of 1..60000 ms")
    stop = Event()
    report = dict(interval_ms=interval_ms,samples=0,failed_scans=0)

    def sample():
        total,count = _tree_sample()
        if total>report.get("sampled_peak_rss_bytes",-1):
            report.update(sampled_peak_rss_bytes=total,processes_at_peak=count)
        report["samples"] += 1

    def run():
        while not stop.wait(interval_ms/1000):
            try:
                sample()
            except OSError:
                report["failed_scans"] += 1

    def finish():
        stop.set()
        thread.join()
        return dict(report)

    sample()
    thread = Thread(target=run,daemon=True)
    thread.start()
    return finish


def _prepare(name,descriptor,max_bytes,previous):
    data = _load(descriptor,max_bytes)
    if previous is None:
        if set(data)&{"plan_only","protocol_sha256","recheck"}:
            raise ValueError("the initial descriptor must contain only process_lots inputs")
        return dict(data,plan_only=True)
    if "round" in data:
        from .process_drift import round_budget
        saved = archive.read(previous,name)
        prior = saved["input"]
        args = prior.get("arguments",{})
        if (prior.get("utility")!="process_lots" or args.get("plan_only") or not args.get("process_regions")
                or "holdout" not in args["raw_csv"]):
            raise ValueError("append a round to a completed process_regions archive")
        if "ticket" in data["round"]:
            from .process_table import _digest
            if data["round"]["ticket"]["data"]["study_sha256"]!=_digest(args):
                raise ValueError("repeat ticket belongs to another study or round")
        if "recheck" not in args and set(data)=={"round","budget"}:
            ledger = dict(budget=data["budget"],rounds=[data["round"]])
        elif set(data)=={"round"} and "rounds" in args.get("recheck",{}):
            ledger = args["recheck"]
            ledger = dict(ledger,rounds=[*ledger["rounds"],data["round"]])
        else:
            raise ValueError("supply budget only on the first round and preserve earlier observations")
        round_budget(ledger)
        return dict(args,recheck=ledger)
    if "holdout" not in data or set(data)-{"holdout","followup","recheck"}:
        raise ValueError("supplement the frozen plan with holdout and optional followup or recheck")
    saved = archive.read(previous,name)
    prior = saved["input"]
    if (prior.get("utility")!="process_lots" or not prior["arguments"].get("plan_only")
            or saved["result"]["status"]!="awaiting_holdout"):
        raise ValueError("expected a pre-acquisition process study with retained models")
    args = dict(prior["arguments"],plan_only=False,protocol_sha256=saved["result"]["protocol_sha256"])
    if "recheck" in data:
        args["recheck"] = data.pop("recheck")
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


def remeasure(filename,name,queries,*,stage="joint",lp_limits=None,windows=None,max_product_splits=None):
    """Predict new or repeated counts on archived lots without the optics backend."""
    return _remeasure(archive.read(filename,name),queries,stage,lp_limits,windows,max_product_splits)


def _remeasure(saved,queries,stage,lp_limits,windows,max_product_splits=None):
    from .process_drift import LPBudget, remeasure as project, count_queries, add_recheck, ProfileMix
    from .process_lots import _acquire, posterior
    from .process_protocol import followup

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
    if follow and stage!="before_followup":
        followup(follow,args["count_options"],lots,evidence,repeats)
    rows = {row["id"] for row in args["job"]["rows"] if row["role"]!="target"}
    if stage=="recheck":
        add_recheck(args["recheck"],lots,repeats,rows,meters,mixture)
    count_queries(queries,windows,lots,rows,meters,mixture)
    lp = LPBudget(lp_limits) if lp_limits is not None else None
    _limits(max_product_splits=max_product_splits)
    usage = dict(limit=max_product_splits,splits=0,relaxed_extrema=0) if max_product_splits else None
    results,excluded = [],[]
    for case in view.get("process_regions",[]):
        for i,region in enumerate(case["regions"]):
            predictions = project(meters,lots,repeats,standards,region,queries,mixture,lp,windows,usage)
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
            combined.append(dict(q,counts=None,reason="incompatible_constraints" if usage else "incompatible_windows"))
        elif not spans or not all(spans):
            combined.append(dict(q,counts=None,reason=results[0]["predictions"][i]["reason"] if spans else "no_region"))
        else:
            combined.append(dict(q,counts=[min(a for a,b in spans),max(b for a,b in spans)]))
    extra = {}
    if usage:
        extra["product_usage"] = usage
    if windows is not None or excluded:
        extra["joint"] = dict(windows=windows,excluded_regions=excluded,
                              status="possible" if results else "excluded" if excluded else "no_region")
    return dict(**extra,status=view["status"],conditioning=view["conditioning"],regions=results,
                predictions=combined,**(dict(lp_usage=lp.used) if lp else {}))


def _mixed_report(pt,bundle,rows):
    """Grade one shared thermal hull without treating opposite misses as a failure."""
    report = pt.mixture(bundle=bundle,rows=rows)
    for i,cell in enumerate(report["cells"]):
        vertices = [v["cells"][i] for v in report["vertices"]]
        grade = "pass" if all(v["decision"]=="pass" for v in vertices) else "unresolved"
        if bundle["data"]["base"]["confirmed"]:
            for row,channel in zip(rows[0],cell["channels"],strict=True):
                unit = "A" if "limits_A" in row else "W"
                lo,hi = channel["predicted_"+unit]
                a,b = row["limits_"+unit]
                if hi<a or b<lo:
                    grade = "fail"
        cell["decision"] = grade
    return report


def _job_bounds(base,box):
    """Pull back each finished cell to physical witness coordinates."""
    from fractions import Fraction
    if "latent_axes" not in base:
        return dict(enumerate(box))
    bounds = {}
    for link in base["latent_axes"]:
        i,a,b = link["job"]
        j,l,h = link["system"]
        x,y = box[j]
        slope = (Fraction(b)-Fraction(a))/(Fraction(h)-Fraction(l))
        if link["sign"]>0:
            bounds[i] = (Fraction(a)+slope*(Fraction(x)-l),Fraction(a)+slope*(Fraction(y)-l))
        else:
            bounds[i] = (Fraction(b)-slope*(Fraction(y)-l),Fraction(b)-slope*(Fraction(x)-l))
    return bounds


def _cohort(region,required,usage):
    """Can all required receivers avoid failure on one common process point?"""
    from itertools import product
    for lot,systems in required.items():
        choices = [list(group.values()) for group in systems.values()]
        for witness in region["lots"][lot]["boxes"]:
            for cells in product(*choices):
                if usage["tested"]>=usage["limit"]:
                    return "budget"
                usage["tested"] += 1
                bounds = {}
                for cell in cells:
                    for i,(low,high) in cell.items():
                        a,b = bounds.get(i,witness[i])
                        bounds[i] = max(low,a),min(high,b)
                if all(a<=b for a,b in bounds.values()):
                    break
            else:
                continue
            break
        else:
            return "excluded"
    return "possible"


def plan_counts(filename,name,receivers,options,budget,*,stage="joint",lp_limits=None,max_pairs=65536,max_joins=None,
                per_system=False,max_product_splits=None,system_weights=None):
    """Cover opposing system decisions with count options, after validation."""
    from itertools import combinations_with_replacement,product
    from . import process_protocol as protocol, process_table as pt
    from .process_lots import posterior

    if type(per_system) is not bool:
        raise ValueError("per_system must be boolean")
    if not receivers or type(max_pairs) is not int or max_pairs<1:
        raise ValueError("give receivers and a positive max_pairs")
    saved = archive.read(filename,name)
    args = saved["input"].get("arguments",{})
    if saved["input"].get("utility")!="process_lots" or not args.get("process_regions"):
        raise ValueError("use a completed process_regions archive")
    rows = {r["id"] for r in args["job"]["rows"] if r["role"]!="target"}
    queries = protocol.queries(options,budget,args["shared_instruments"],args["lots"],rows,post=True)
    account = {}
    if stage=="recheck" and "rounds" in args.get("recheck",{}):
        from .process_drift import round_budget
        ledger = args["recheck"]
        remaining = round_budget(ledger)
        account = dict(total=ledger["budget"],remaining=remaining,spent=ledger["budget"]-remaining)
        budget = min(budget,remaining)
    view = posterior(saved["result"],stage=stage)
    tables = {s["id"]:s["table"]["data"] for s in view["systems"] if "same_lot" in s}
    digest = pt._digest(args)
    _limits(max_joins=max_joins,max_product_splits=max_product_splits)
    usage = dict(limit=max_joins,tested=0)
    cohorts = {}
    scores = {}
    reports = []
    configurations = {}
    for request in receivers:
        bundle = request["bundle"]
        data = bundle["data"]
        base = data["base"]
        system = base["id"]
        if (set(request)!={"bundle","rows"} or data["study_sha256"]!=digest or system not in tables
                or data["format"] not in ("process-films-2","process-films-3")):
            raise ValueError("use enclosed same_lot receivers from this archive")
        configurations.setdefault(system,[]).append(len(reports))
        expected = tables[system]
        if "thermal" in data or data["format"]=="process-films-3":
            expected = dict(expected,domain=[],models=[dict(m,ranges=[[] for _ in m["process_boxes"]])
                                                      for m in expected["models"]])
        if base!=expected:
            raise ValueError("receiver and archive conditioning differ")
        if "illumination_vertices" in data.get("thermal",{}):
            if not all(isinstance(vertex,list) for vertex in request["rows"]):
                raise ValueError("give one detector row list per heating vertex")
            report = _mixed_report(pt,**request)
        else:
            report = pt.replay(**request)
        reports.append(dict(bundle_sha256=bundle["sha256"],rows=request["rows"],result=report))
        links = base["conditioning"]["cell_regions"]
        grades = {}
        candidates = {}
        boxes = {m["id"]:m["process_boxes"] for m in base["models"]}
        for cell in report["cells"]:
            model = cell["model"]
            for ref in links[model][cell["index"]]:
                key = model,ref["profile"],ref["region"]
                grades.setdefault(key,set()).add(cell["decision"])
                if max_joins and cell["decision"]!="fail":
                    idx = cell["index"]
                    candidates.setdefault(key,{})[idx] = _job_bounds(base,boxes[model][idx])
        for key,values in grades.items():
            if max_joins:
                systems = cohorts.setdefault(key,{}).setdefault(base["same_lot"],{})
                active = candidates.get(key,{})
                if system in systems:
                    active = {i:c for i,c in active.items() if i in systems[system]}
                systems[system] = active
            scores.setdefault(key,[]).append(next(iter(values)) if len(values)==1 else "unresolved")

    # A counterexample in any required configuration excludes a region.
    # Unresolved regions can represent either decision, including a self pair.
    def aggregate(values):
        return "fail" if "fail" in values else "pass" if set(values)=={"pass"} else "unresolved"

    if system_weights is not None and (
            not per_system or not isinstance(system_weights,dict) or set(system_weights)!=set(configurations)
            or any(type(w) is not int or w<=0 for w in system_weights.values())):
        raise ValueError("system_weights requires per_system and one positive integer per receiver system")
    groups = {system:{"pass":[],"fail":[],"unresolved":[]}
              for system in (configurations if per_system else [None])}
    # A refined projection can remove an archived outer region. Match by
    # its stable coordinates before assigning the plan-local region IDs.
    counts = None
    refinement = {}
    excluded = set()
    if max_product_splits:
        counts = _remeasure(saved,queries,stage,lp_limits,None,max_product_splits)
        omitted = counts.get("joint",{}).get("excluded_regions",[])
        excluded = {(r["model"],r["profile"],r["region"]) for r in omitted}
        refinement = dict(product_usage=counts["product_usage"],excluded_regions=omitted)
    regions = []
    for case in view.get("process_regions",[]):
        for i,_ in enumerate(case["regions"]):
            key = case["model"],case["profile"],i
            if key in excluded:
                continue
            values = scores[key]
            if len(values)!=len(receivers):
                raise ValueError("incomplete process region links")
            grade = aggregate(values)
            context = {}
            if max_joins and grade=="unresolved":
                status = _cohort(case["regions"][i],cohorts[key],usage)
                context["joint_cells"] = status
                if status=="excluded":
                    grade = "fail"
            token = str(len(regions))
            if per_system:
                decisions = context["by_system"] = {}
                for system,indices in configurations.items():
                    individual = aggregate([values[j] for j in indices])
                    if max_joins and individual=="unresolved":
                        lot = tables[system]["same_lot"]
                        # Same system, so a shared index is required across
                        # configurations. Each linked cell already hits this region.
                        if not cohorts[key][lot][system]:
                            individual = "fail"
                    decisions[system] = individual
                    groups[system][individual].append(token)
            else:
                groups[None][grade].append(token)
            regions.append(dict(id=token,model=key[0],profile=key[1],region=i,
                                decisions=values,decision=grade,**context))
    pairs = []
    for system,classes in groups.items():
        yes,no,unknown = classes["pass"],classes["fail"],classes["unresolved"]
        p,f,u = len(yes),len(no),len(unknown)
        if len(pairs)+p*f+(p+f)*u+u*(u+1)//2>max_pairs:
            raise ValueError("system decision pairs exceed max_pairs")
        conflicts = (list(product(yes,no))+list(product(yes+no,unknown))
                     +list(combinations_with_replacement(unknown,2)))
        pairs.extend((a,b,system) if per_system else (a,b) for a,b in conflicts)
    if counts is None:
        counts = _remeasure(saved,queries,stage,lp_limits,None)
    cases = [dict(id=r["id"],option_counts=c["predictions"])
             for r,c in zip(regions,counts["regions"],strict=True)]
    plan = protocol.choose(options,budget,cases,pairs=pairs,system_weights=system_weights)
    plan.update(refinement)
    if per_system:
        from collections import Counter
        total = Counter(pair[2] for pair in pairs)
        left = Counter(pair[2] for pair in plan["remaining"])
        plan["by_system"] = {system:dict(pairs=total[system],separated=total[system]-left[system])
                             for system in configurations}
    if plan["selected"] and (stage=="joint" and "recheck" not in args
                             or stage=="recheck" and "rounds" in args.get("recheck",{})):
        selected = [opt for opt in options if opt["id"] in plan["selected"]]
        ticket = dict(study_sha256=digest,stage=stage,options=selected,budget=budget,
                      decision_sha256=pt._digest(dict(receivers=reports,regions=regions,plan=plan)))
        plan["ticket"] = dict(data=ticket,sha256=pt._digest(ticket))
    if account:
        plan["account"] = account
    return dict(plan=plan,regions=regions,receivers=reports,conditioning=view["conditioning"],
                **(dict(join_usage=usage) if max_joins else {}),
                status=view["status"],**(dict(lp_usage=counts["lp_usage"]) if lp_limits else {}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peak-rss",action="store_true",
                        help="report process and child peak resident bytes to stderr on Linux/macOS")
    parser.add_argument("--tree-rss-ms",type=int,help="also sample Linux tree RSS at this interval")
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
    export.add_argument("--conditioning",choices=("joint","before_followup","recheck"))
    predict = commands.add_parser("remeasure")
    predict.add_argument("filename")
    predict.add_argument("name")
    predict.add_argument("--stage",choices=("joint","before_followup","recheck"),default="joint")
    design = commands.add_parser("plan-counts")
    design.add_argument("filename")
    design.add_argument("name")
    args = parser.parse_args()
    finish = None
    if args.peak_rss or args.tree_rss_ms is not None:
        try:
            peak_rss()
            if args.tree_rss_ms is not None:
                finish = sample_tree(args.tree_rss_ms)
        except (OSError,ImportError,ValueError) as exc:
            parser.error(str(exc))
    try:
        if args.command=="estimate":
            print(json.dumps(estimate(args.descriptor,name=args.name,previous=args.previous,max_bytes=args.max_bytes)))
        elif args.command=="plan-counts":
            print(json.dumps(plan_counts(args.filename,args.name,**json.load(sys.stdin)),allow_nan=False))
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
    finally:
        if args.peak_rss or finish:
            extra = dict(tree=finish()) if finish else {}
            print(json.dumps(dict(peak_rss(),**extra)),file=sys.stderr)
