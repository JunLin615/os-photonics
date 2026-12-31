"""Transfer material hypotheses to independent deposition lots."""
from copy import deepcopy
import json
from math import fsum, isfinite
import sys

from . import solve as kernel
from .process_drift import LPBudget, assess, check_windows


def _named(value):
    return isinstance(value,str) and value.strip()


def _status(parts):
    return "excluded" if "excluded" in parts else "possible" if "possible" in parts else "feasible"


def _acquire(raw, lots, meters, standards):
    from .coating_manifest import _rows, _digest

    raw = dict(raw)
    calibration = {}
    if "certificates" in raw:
        from .process_protocol import certificates
        if standards or "standards" not in raw:
            raise ValueError("pair certificates with a standard acquisition file and omit transfer_standards")
        standards,calibration["certificates"] = certificates(raw.pop("certificates"))
    transfer = None
    if "standards" in raw:
        transfer = raw.pop("standards")
        if (not isinstance(transfer,dict) or set(transfer)!={"source","text"}
                or not _named(transfer["source"]) or not standards
                or any("readings" in s for s in standards)):
            raise ValueError("supply a sourced standards CSV and a roster without readings")
        standards = [dict(s,readings=[]) for s in standards]
    repeats = {}
    if "replicates" in raw:
        if raw["replicates"]!="joint":
            raise ValueError("use joint for repeated acquisitions")
        raw = {k:v for k,v in raw.items() if k!="replicates"}
    else:
        repeats = None
    split = "holdout" in raw
    files = [("fit",raw),("holdout",raw["holdout"])] if split else [("all",raw)]
    for role,file in files:
        keys = {"text","source","holdout"} if role=="fit" else {"text","source"}
        if set(file)!=keys or not _named(file["source"]):
            raise ValueError("supply raw_csv source and text per file")
    if not meters or any("references" in m for m in meters) or any("readings" in lot for lot in lots):
        raise ValueError("supply shared meter and lot rosters without embedded readings or references")
    lots = [dict(lot,readings={}) for lot in lots]
    meters = [dict(m,references=[]) for m in meters]
    by_lot = {lot["id"]:lot for lot in lots}
    by_meter = {m["id"]:m for m in meters}
    seen, evidence = set(), {}
    header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts"
    for role,file in files:
        ids = {}
        for line,item in _rows(file["text"],header):
            key, instrument = item["acquisition"], item["instrument"]
            name, row = item["lot"], item["row"]
            if not _named(key) or key in seen or instrument not in by_meter:
                raise ValueError(f"invalid acquisition or instrument at line {line}")
            seen.add(key)
            if split and (by_lot[name]["role"] if name in by_lot else "fit")!=role:
                raise ValueError(f"wrong acquisition split for {key}")
            ids[key] = line
            data = {k:float(item[k]) for k in ("time_s","counts","error_counts")}
            if not name and not row and item["power"]:
                by_meter[instrument]["references"].append(dict(data,power=float(item["power"])))
            elif name in by_lot and row and not item["power"]:
                values = by_lot[name]["readings"]
                observation = dict(data,instrument=instrument)
                if row not in values:
                    values[row] = observation
                elif repeats is not None:
                    repeats.setdefault((name,row),[]).append(observation)
                else:
                    raise ValueError(f"repeated observation at line {line}")
            else:
                raise ValueError(f"unknown, mixed or repeated observation at line {line}")
        evidence[role] = dict(source=file["source"],sha256=_digest(file["text"]),lines=ids)
    evidence = evidence if split else evidence["all"]
    if repeats is not None:
        evidence["extra_readings"] = [dict(lot=k,row=r,count=len(v)) for (k,r),v in repeats.items()]
    if transfer is not None:
        by_standard = {s["id"]:s for s in standards}
        ids = {}
        columns = "acquisition,instrument,time_s,standard,counts,error_counts"
        for line,item in _rows(transfer["text"],columns):
            key, instrument, name = item["acquisition"],item["instrument"],item["standard"]
            if not _named(key) or key in seen or instrument not in by_meter or name not in by_standard:
                raise ValueError(f"invalid standard acquisition at line {line}")
            seen.add(key)
            ids[key] = line
            data = {k:float(item[k]) for k in ("time_s","counts","error_counts")}
            by_standard[name]["readings"].append(dict(data,instrument=instrument))
        evidence["standards"] = dict(source=transfer["source"],sha256=_digest(transfer["text"]),lines=ids)
    evidence.update(calibration)
    return lots, meters, evidence, repeats or {}, standards



def solve(*, job, models, lots, systems=None, shared_instruments=None, max_groups=1024, raw_csv=None,
          forecast_counts=None, forecast_steps=32, transfer_standards=(),
          count_options=None, count_budget=None, plan_only=False, protocol_sha256=None, calibration_ranges=False,
          lp_limits=None, process_regions=False, recheck=None, max_product_splits=None):
    """Fit fixed material alternatives on whole lots, then check joint held readings."""
    if job.get("task")!="processcover" or "instruments" in job:
        raise ValueError("supply a processcover template with instruments on individual lots")
    if type(calibration_ranges)!=bool or (calibration_ranges and not shared_instruments):
        raise ValueError("calibration_ranges requires a boolean and shared instruments when enabled")
    if type(process_regions)!=bool or (process_regions and (not calibration_ranges or raw_csv is None)):
        raise ValueError("process_regions requires calibration_ranges and raw_csv")
    if max_product_splits is not None and (type(max_product_splits) is not int or max_product_splits<1
            or not process_regions or "profile_mix" not in raw_csv or "profile_times_s" not in raw_csv):
        raise ValueError("max_product_splits requires a positive integer and timed process_regions")
    lp = LPBudget(lp_limits) if lp_limits is not None else None
    if lp and not shared_instruments:
        raise ValueError("lp_limits requires shared instruments")
    repeats = {}
    spectra = acquired = variants = mixture = None
    if type(plan_only)!=bool or (plan_only and (raw_csv is None or "holdout" in raw_csv)):
        raise ValueError("plan_only requires raw training data without a holdout file")
    if plan_only or protocol_sha256 is not None:
        from .coating_manifest import _digest
        if raw_csv is None or (not plan_only and "holdout" not in raw_csv):
            raise ValueError("use separate raw training and holdout files")
        fixed = {k:v for k,v in raw_csv.items() if k not in ("holdout","followup")}
        protocol = dict(job=job,models=models,lots=lots,systems=systems,shared_instruments=shared_instruments,
                        max_groups=max_groups,raw_csv=fixed,forecast_counts=forecast_counts,forecast_steps=forecast_steps,
                        transfer_standards=transfer_standards,count_options=count_options,count_budget=count_budget)
        if calibration_ranges:
            protocol["calibration_ranges"] = True
        if process_regions:
            protocol["process_regions"] = True
        if max_product_splits is not None:
            protocol["max_product_splits"] = max_product_splits
        if lp:
            protocol["lp_limits"] = lp_limits
        digest = _digest(json.dumps(protocol,sort_keys=True,separators=(",",":"),allow_nan=False))
        if protocol_sha256 is not None and protocol_sha256!=digest:
            raise ValueError("the pre-acquisition protocol changed")

    if raw_csv is not None:
        raw_csv = dict(raw_csv)
        follow = raw_csv.pop("followup",None)
        if follow is not None and (plan_only or protocol_sha256 is None):
            raise ValueError("followup requires the blind protocol_sha256")
        if "profile_mix" in raw_csv:
            if ({"profile_set","profiles"} & raw_csv.keys() or
                    any("profile" in r and r["role"]=="target" for r in job["rows"])):
                raise ValueError("use profile_mix alone on measurement rows")
            mixture = raw_csv["profile_set"] = raw_csv.pop("profile_mix")
            if not isinstance(mixture,dict) or len(mixture)<2:
                raise ValueError("mix at least two line profiles")
            from .process_drift import ProfileMix
            mixture = ProfileMix(mixture,raw_csv.pop("profile_times_s",None))
        if "profile_set" in raw_csv:
            from .process_protocol import profiles
            files = raw_csv.pop("profile_set")
            if (not isinstance(files,dict) or not files or not all(map(_named,files))
                    or "profiles" in raw_csv):
                raise ValueError("use a named profile_set instead of profiles")
            variants = {k:profiles(job,file) for k,file in files.items()}
            job = next(iter(variants.values()))[0]
        if "profiles" in raw_csv:
            from .process_protocol import profiles
            job,spectra = profiles(job,raw_csv.pop("profiles"))
        lots, shared_instruments, evidence, repeats, transfer_standards = _acquire(
            raw_csv,lots,shared_instruments,transfer_standards)
    if forecast_counts is not None and (not shared_instruments or not forecast_counts):
        raise ValueError("count forecasts require shared instruments and nonempty queries")
    readings,prospective = set(),set()
    for row in job["rows"]:
        if "profile" in row:
            raise ValueError("supply raw_csv.profiles for each profile")
        if row["role"]=="target":
            continue
        if row["role"] not in ("observe","prospective") or row.keys() & {"value","abs_error","counts","error_counts","instrument","time_s"}:
            raise ValueError("use observation templates without readings")
        (readings if row["role"]=="observe" else prospective).add(row["id"])
    if count_options is not None:
        from .process_protocol import queries, choose
        requested = queries(count_options,count_budget,shared_instruments,lots,readings|prospective)
        if prospective-{r["row"] for r in requested}:
            raise ValueError("unused prospective measurement")
    elif prospective or count_budget is not None:
        raise ValueError("supply count_options")
    if not readings or not models or not lots:
        raise ValueError("supply observations, models and lots")
    for records in (models,lots):
        ids = [r["id"] for r in records]
        if not all(_named(r["source"]) and _named(r["id"]) for r in records) or len(set(ids))!=len(ids):
            raise ValueError("use unique ids and cite sources")
    if {lot["role"] for lot in lots}!={"fit","holdout"}:
        raise ValueError("split whole lots between fit and holdout")
    if any(set(lot["readings"])!=(set() if plan_only and lot["role"]=="holdout" else readings) for lot in lots):
        raise ValueError("supply one reading per observation on each lot")
    if raw_csv is not None and follow is not None:
        from .process_protocol import followup
        if calibration_ranges:
            prior_lots,prior_repeats = deepcopy((lots,repeats))
        acquired = followup(follow,count_options,lots,evidence,repeats)
    labels = {layer["material_id"] for d in job["stacks"] for face in ("layers","back_layers")
              for layer in d["stack"].get(face,[]) if "material_id" in layer}
    keys = set(models[0]["indices"])
    if not keys or not keys<=labels or not all(map(_named,keys)):
        raise ValueError("name materials present in the stacks")
    shared = {m["id"] for m in shared_instruments or []}
    if shared & {m["id"] for lot in lots for m in lot.get("instruments",[])}:
        raise ValueError("use distinct shared and local instrument ids")
    used = {r["instrument"] for lot in lots for r in lot["readings"].values() if "time_s" in r}
    used.update(r["instrument"] for group in repeats.values() for r in group)
    used.update(r["instrument"] for standard in transfer_standards for r in standard["readings"])
    used.update(q["instrument"] for q in (count_options or []))
    used.update(q["instrument"] for q in (forecast_counts or []))
    if shared != used:
        raise ValueError("match every timed reading to a shared meter")
    if shared_instruments or transfer_standards:
        check_windows(shared_instruments or [],lots,repeats,transfer_standards)
        if mixture and mixture.times!=(None,):
            from .process_drift import _number
            for lot in lots:
                for row,item in lot["readings"].items():
                    for sample in [item]+repeats.get((lot["id"],row),[]):
                        mixture.at(_number(sample["time_s"]))
    if recheck is not None:
        from .process_drift import add_recheck
        if not process_regions or plan_only:
            raise ValueError("recheck requires a completed process_regions study")
        checked_lots,checked_repeats = deepcopy((lots,repeats))
        add_recheck(recheck,checked_lots,checked_repeats,readings|prospective,shared_instruments,mixture)
    cases = []
    scenarios = ([(model,k,case) for model in models for k,(case,_) in variants.items()]
                 if variants else [(model,None,job) for model in models])
    for model,profile_id,case in scenarios:
        if set(model["indices"])!=keys:
            raise ValueError("override the same materials for all alternatives")
        stacks = deepcopy(job["stacks"])
        for device in stacks:
            for face in ("layers","back_layers"):
                for layer in device["stack"].get(face,[]):
                    label = layer.get("material_id")
                    if label in keys:
                        layer["n"] = model["indices"][label]
        for lot in lots:
            rows = []
            for row in case["rows"]:
                if row["role"]=="target":
                    rows.append(row)
                    continue
                if row["role"]=="prospective" or (plan_only and lot["role"]=="holdout"):
                    # A passive fraction on [0,1] never constrains a process box.
                    rows.append(dict(row,role="fit",value=.5,abs_error=.5))
                    continue
                reading = lot["readings"][row["id"]]
                if set(reading)=={"time_s","instrument","counts","error_counts"}:
                    # Leave this optical fraction unconstrained until joint projection.
                    reading = dict(value=.5,abs_error=.5)
                if set(reading) not in ({"value","abs_error"},{"instrument","counts","error_counts"}):
                    raise ValueError("give a power fraction or raw meter reading")
                # Verify the entire lot on the same boxes without fitting it.
                rows.append(dict(row,role="fit" if lot["role"]=="fit" else "verify",**reading))
            cases.append(dict(job,stacks=stacks,rows=rows,instruments=lot.get("instruments",[])))
    results = iter(kernel(cases))
    if mixture:
        from .process_protocol import blend
        results = blend(results,mixture.names,len(lots))
        if mixture.times!=(None,):
            evidence["profile_times_s"] = list(map(float,mixture.times))
        scenarios = [(model,None,job) for model in models]
        evidence["profile_mix"] = {k:meta for k,(_,meta) in variants.items()}
    reports = []
    for model,profile_id,case in scenarios:
        training, held, records = [], [], []
        for lot in lots:
            r = next(results)["result"]
            records.append((lot,r))
            entry = dict(id=lot["id"],source=lot["source"],budget=r["budget"])
            if lot["role"]=="fit":
                training.append(dict(entry,fit=r["initial"]))
                continue
            boxes = r["boxes"]
            # These ranges include instrument references, never the held readings.
            blind = {name:[min(b["ranges"][i][0] for b in boxes),
                           max(b["ranges"][i][1] for b in boxes)] if boxes else None
                     for i,name in enumerate(r["row_ids"])}
            if mixture:
                from .process_drift import mix_ranges
                entry["profile_fractions"] = {name:mix_ranges(boxes,i) if boxes else None
                                               for i,name in enumerate(r["row_ids"])}
            held.append(dict(entry,blind_fractions=blind,blind=r["initial"],joint=None if plan_only else r["conditioned"]))
        status = _status([item["fit"]["status"] for item in training])
        extra = {}
        if shared_instruments is not None:
            fit_records = [r for r in records if r[0]["role"]=="fit"]
            settings = dict(lp=lp,mixture=mixture,regions=process_regions,max_product_splits=max_product_splits)
            fit = assess(shared_instruments, fit_records, max_groups, repeats,
                         transfer_standards,calibration_ranges,**settings)
            status = fit["status"]
            extra = dict(lot_scope="before_shared_readings", shared_training=fit, shared_joint=None if plan_only or status=="excluded" else
                         assess(shared_instruments, records, max_groups, repeats, transfer_standards, calibration_ranges,**settings))
            if recheck is not None and status!="excluded":
                checked = [(lot,r) for lot,(_,r) in zip(checked_lots,records)]
                extra["shared_recheck"] = assess(shared_instruments,checked,max_groups,
                                                 checked_repeats,transfer_standards,True,**settings)
            if calibration_ranges and acquired and status!="excluded":
                prior = [(lot,r) for lot,(_,r) in zip(prior_lots,records)]
                extra["shared_before_followup"] = assess(shared_instruments,prior,max_groups,
                                                        prior_repeats,transfer_standards,True,**settings)
            for label,queries in (("option_counts",requested if count_options is not None else None),
                                  ("blind_counts",forecast_counts)):
                if queries is None or status=="excluded":
                    continue
                from .process_drift import forecast
                usage = None
                if max_product_splits:
                    usage = dict(limit=max_product_splits,splits=0,relaxed_extrema=0)
                    extra[label+"_product_usage"] = usage
                extra[label] = forecast(shared_instruments,fit_records,repeats,
                    held,queries,forecast_steps,transfer_standards,lp=lp,mixture=mixture,product_usage=usage)
        if variants and not mixture:
            extra["profile_id"] = profile_id
        reports.append(dict(id=model["id"],source=model["source"],training=training,status=status,**extra,
                            holdouts=held if status!="excluded" else []))
    if variants and not mixture:
        from .process_protocol import merge_profiles
        reports = merge_profiles(reports,models,plan_only)
        evidence["profile_set"] = {k:meta for k,(_,meta) in variants.items()}
    retained = [m for m in reports if m["status"]!="excluded"]
    # A single material alternative must transfer across *all* reserve lots.
    if plan_only:
        joint = []
    elif shared_instruments is None:
        joint = [_status([m["status"]]+[h["joint"]["status"] for h in m["holdouts"]]) for m in retained]
    else:
        joint = [m["shared_joint"]["status"] for m in retained]
    transfer = ("no_training_model" if not joint else "feasible" if "feasible" in joint
                else "possible" if "possible" in joint else "excluded")
    if plan_only and retained:
        transfer = "awaiting_holdout"
    result = dict(source=job["source"],kind=job["kind"],models=reports,
                retained=[r["id"] for r in retained],status=transfer)

    if recheck is not None:
        result["recheck"] = deepcopy(recheck)
    if lp:
        result["lp_usage"] = lp.used
    if count_options is not None:
        result["count_plan"] = choose(count_options,count_budget,retained)
        if not plan_only and protocol_sha256 is not None and set(acquired or {})!=set(result["count_plan"]["selected"]):
            raise ValueError("supply exactly the selected followup measurements")
    if plan_only or protocol_sha256 is not None:
        result["protocol_sha256"] = digest
    if spectra:
        evidence["profiles"] = spectra
    if transfer_standards:
        result["transfer_standards"] = deepcopy(transfer_standards)
    if shared_instruments:
        result["meter_domains"] = [dict(id=m["id"],source=m["source"],valid_s=m.get("valid_s"))
                                   for m in shared_instruments]
    if raw_csv is not None:
        result["raw_csv"] = evidence
    if systems is not None:
        if not systems or len({s["id"] for s in systems})!=len(systems):
            raise ValueError("supply distinct system designs")
        candidates = [m for m in models if m["id"] in result["retained"]]
        confirmed = any(m["status"]=="feasible" for m in retained)
        for system in systems:
            if "same_lot" in system:
                if (not process_regions or not system.get("export_process_boxes")
                        or system["same_lot"] not in {l["id"] for l in lots}):
                    raise ValueError("same_lot requires a known lot, process_regions and exported process boxes")
                if "latent_axes" in system:
                    _latent(job,system)
                    continue
                for field,default in (("scale_range",[1,1]),("layer_radius_nm",None),("error_axes",[]),
                                      ("resolution_nm",None),("max_boxes",1023),("stacks",None)):
                    if system.get(field,default)!=job.get(field,default):
                        raise ValueError(f"same_lot requires identical {field}")
        result["systems"] = [_predict(candidates,system,confirmed,transfer,job) for system in systems]
        if raw_csv is not None:
            result["acceptance"] = {s["id"]:s["decision"] if transfer=="feasible" else "unresolved"
                                    for s in result["systems"]}
    return result


def _latent(job,system):
    """Compile one-to-one shared coordinates. Local layer errors stay independent."""
    def axes(spec):
        result = {"scale":spec.get("scale_range",[1,1])}
        for i,r in enumerate(spec["layer_radius_nm"]):
            result[f"layer:{i}"] = [-r,r]
        for axis in spec.get("error_axes",[]):
            result["error:"+axis["id"]] = [-1,1]
        return {name:[i,*span] for i,(name,span) in enumerate(result.items()) if span[0]<span[1]}

    source,target = axes(job),axes(system)
    links = system["latent_axes"]
    used,seen = set(),set()
    compiled = []
    if "same_lot" not in system or not isinstance(links,list) or not links:
        raise ValueError("latent_axes needs a same_lot and at least one shared axis")
    for link in links:
        if (set(link)!={"job","system","sign"} or link["job"] not in source or link["system"] not in target
                or type(link["sign"]) is not int or link["sign"] not in (-1,1)
                or link["job"] in used or link["system"] in seen):
            raise ValueError("link distinct nonconstant job and system axes with sign +1 or -1")
        used.add(link["job"])
        seen.add(link["system"])
        compiled.append(dict(job=source[link["job"]],system=target[link["system"]],sign=link["sign"]))
    return compiled


def _latent_cells(links,lookup,boxes):
    from fractions import Fraction

    def project(box,side):
        result = []
        for link in links:
            i,l,h = link[side]
            a,b = box[i]
            width = Fraction(h)-Fraction(l)
            lo,hi = (Fraction(a)-Fraction(l))/width,(Fraction(b)-Fraction(l))/width
            result.append((1-hi,1-lo) if side=="system" and link["sign"]<0 else (lo,hi))
        return tuple(result)

    # Group repeated projections from independent coordinates. Closed faces
    # matter when the witness is attainable only at a subdivision boundary.
    groups = {}
    for box,refs in lookup.items():
        group = groups.setdefault(project(box,"job"),{})
        for ref in refs:
            group[ref["profile"],ref["region"]] = ref
    cache = {}
    matched = set()
    result = {}
    for i,box in enumerate(boxes):
        point = project(box,"system")
        if point not in cache:
            refs = {}
            for span,values in groups.items():
                if all(a<=d and c<=b for (a,b),(c,d) in zip(point,span)):
                    matched.add(span)
                    refs.update(values)
            cache[point] = list(refs.values())
        if cache[point]:
            result[i] = cache[point]
    if len(matched)!=len(groups):
        raise ValueError("system grid misses retained latent coordinates")
    return result


def _lot_cells(system,data,regions,info):
    """Join by physical process coordinates, never by enumeration order."""
    lot = data["same_lot"]
    if lot!=system.get("same_lot"):
        raise ValueError("changed lot binding")
    links = {}
    def key(box):
        return tuple(map(tuple,box))

    for case in regions:
        lookup = links.setdefault(case["model"],{})
        for i,region in enumerate(case["regions"]):
            ref = dict(profile=case["profile"],region=i,coarse=region["coarse"],status=region["status"])
            for box in region["lots"][lot]["boxes"]:
                lookup.setdefault(key(box),[]).append(ref)
    reports = {r["model_id"]:r for r in system["models"]}
    models,filtered,bindings = [],[],{}
    for model in data["models"]:
        name = model["id"]
        lookup = links[name]
        boxes = model["process_boxes"]
        if "latent_axes" in data:
            matches = _latent_cells(data["latent_axes"],lookup,boxes)
            keep = list(matches)
            bindings[name] = list(matches.values())
        else:
            keep = [i for i,b in enumerate(boxes) if key(b) in lookup]
            if not keep or len(keep)!=len(lookup):
                raise ValueError("cannot match every retained lot cell to the exported grid")
            bindings[name] = [lookup[key(boxes[i])] for i in keep]
        table = dict(model)
        for field in ("process_boxes","layer_boxes_nm","ranges","integrated_W","grades"):
            if field in model:
                table[field] = [model[field][i] for i in keep]
        bands = [[min(a for a,b in col),max(b for a,b in col)]
                 for col in zip(*table["integrated_W"])]
        filtered.append(dict(reports[name],decision=_decision(table["grades"]),
                             boxes=len(keep),ranges_W=bands))
        models.append(table)
    return filtered,dict(data,models=models,conditioning=dict(info,same_lot=lot,cell_regions=bindings))


def posterior(result, *, stage="joint"):
    """Condition fresh systems on a completed raw study, preserving the blind result."""
    from .process_table import _digest
    if ("raw_csv" not in result or result["status"]=="awaiting_holdout"
            or stage not in ("before_followup","joint","recheck")):
        raise ValueError("choose joint, recheck or before_followup on a completed raw study")
    if stage=="recheck" and "recheck" not in result:
        raise ValueError("missing recheck windows")
    key = "shared_"+stage
    retained = {}
    regions = []
    for model in result["models"]:
        if model["status"]=="excluded":
            continue
        cases = model.get("profiles",{None:model})
        eligible = {}
        for name,case in cases.items():
            if case["status"]=="excluded":
                continue
            if case.get(key) is None:
                raise ValueError("before_followup requires calibration_ranges and followup readings")
            status = case[key]["status"]
            if status!="excluded":
                eligible[name] = status
                if "regions" in case[key]:
                    regions.append(dict(model=model["id"],profile=name,regions=case[key]["regions"]))
        if eligible:
            entry = dict(status="feasible" if "feasible" in eligible.values() else "possible")
            if "profiles" in model:
                entry["profiles"] = eligible
            retained[model["id"]] = entry
    confirmed = any(m["status"]=="feasible" for m in retained.values())
    status = ("feasible" if confirmed else "possible" if retained else
              "excluded" if result["retained"] else "no_training_model")
    info = dict(stage=stage,retained=retained)
    if stage=="recheck":
        info["recheck"] = deepcopy(result["recheck"])
    if "protocol_sha256" in result:
        info["protocol_sha256"] = result["protocol_sha256"]
    for field in ("fit","holdout","followup","standards","certificates","profiles"):
        if field=="followup" and stage=="before_followup":
            continue
        if field in result["raw_csv"]:
            info[field+"_sha256"] = result["raw_csv"][field]["sha256"]
    if "sha256" in result["raw_csv"]:
        info["raw_sha256"] = result["raw_csv"]["sha256"]
    if "profile_mix" in result["raw_csv"]:
        info["profile_mix_sha256"] = {k:v["sha256"] for k,v in result["raw_csv"]["profile_mix"].items()}
    if "profile_times_s" in result["raw_csv"]:
        info["profile_times_s"] = result["raw_csv"]["profile_times_s"]
    if "profile_set" in result["raw_csv"]:
        info["profile_set_sha256"] = {k:v["sha256"] for k,v in result["raw_csv"]["profile_set"].items()}
    systems = []
    for system in result.get("systems",[]):
        reports = [m for m in system["models"] if m["model_id"] in retained]
        if "table" in system:
            table = system["table"]
            data = table["data"]
            if table["sha256"]!=_digest(data):
                raise ValueError("changed blind table")
            data = dict(data,confirmed=confirmed,transfer=status,
                        models=[m for m in data["models"] if m["id"] in retained],
                        conditioning=info)
            if "same_lot" in system or "same_lot" in data:
                reports,data = _lot_cells(system,data,regions,info)
        decision = _decision([m["decision"] for m in reports]) if confirmed else "unresolved"
        view = dict(system,models=reports,decision=decision,channels=[])
        for i,channel in enumerate(system["channels"]):
            spans = [m["ranges_W"][i] for m in reports]
            band = [min(a for a,b in spans),max(b for a,b in spans)] if spans else None
            view["channels"].append(dict(channel,predicted_W=band))
        if "table" in system:
            view["table"] = dict(data=data,sha256=_digest(data))
        systems.append(view)
    return dict(status=status,conditioning=info,systems=systems,
                **(dict(process_regions=regions) if regions else {}),
                acceptance={s["id"]:s["decision"] for s in systems})


def _predict(candidates,system,confirmed,transfer,job):
    """Independent fresh process boxes. Score all channels on each common box."""
    def power(x):
        if type(x) not in (int,float) or not isfinite(x) or x<0:
            raise ValueError("need finite nonnegative watts")
        return x

    extra = {}
    if "profiles" in system:
        from .process_protocol import profiles
        system = system.copy()
        file = system.pop("profiles")
        system,extra["profiles"] = profiles(system,file,system=True)
        extra["expanded_rows"] = system["rows"]
    spec = deepcopy(system)
    name = spec.pop("id")
    if "same_lot" in spec:
        extra["same_lot"] = spec.pop("same_lot")
    latent = _latent(job,system) if "latent_axes" in spec else None
    spec.pop("latent_axes",None)
    export = spec.pop("export_table",False)
    coordinates = spec.pop("export_process_boxes",False)
    if type(coordinates) is not bool or coordinates and not export:
        raise ValueError("export_process_boxes requires export_table")
    if type(export) is not bool:
        raise ValueError("expected boolean export_table")
    tables = []
    n_layers = sum(len(device.get("layer_errors_nm",[])) for device in spec["stacks"])
    if not _named(name) or set(spec)-{"source","stacks","rows","scale_range","layer_radius_nm",
                                      "resolution_nm","max_boxes","error_axes"}:
        raise ValueError("expected named design, process settings and beam rows")
    channels = []
    for row in spec["rows"]:
        low,high = map(power,row.pop("limits_W"))
        if low>high or set(row)-{"id","device","quantity","samples","layer_span","uncovered_W"}:
            raise ValueError("require fresh power channels with ordered limits")
        for ray in row["samples"]:
            if "weight" in ray:
                raise ValueError("supply power_W instead of weight")
            ray["weight"] = power(ray.pop("power_W"))
        watts = fsum(r["weight"] for r in row["samples"])
        missing = power(row.pop("uncovered_W",0))
        power(watts+missing)
        channels.append(dict(id=row["id"],covered_W=watts,uncovered_W=missing,limits_W=[low,high]))
        row.update(role="target",limits=[0,1])
    if export:
        # Keep the integrated Taylor bounds and add single-ray columns.
        singles = [dict(row,samples=[dict(ray,weight=1)]) for row in spec["rows"] for ray in row["samples"]]
        for i,row in enumerate(singles):
            row["id"] = "table:"+str(i)
            while any(c["id"]==row["id"] for c in channels):
                row["id"] = "_"+row["id"]
        spec["rows"].extend(singles)
    reports = []
    for model in candidates:
        stacks = deepcopy(spec["stacks"])
        used = set()
        for device in stacks:
            for face in ("layers","back_layers"):
                for layer in device["stack"].get(face,[]):
                    label = layer.get("material_id")
                    if label in model["indices"]:
                        layer["n"] = model["indices"][label]
                        used.add(label)
        if not used:
            raise ValueError("system has no material in common with training")
        r = kernel(dict(spec,task="processcover",kind="synthetic",stacks=stacks,min_pass=1))["result"]
        if export:
            tables.append(dict(id=model["id"],source=model["source"],budget=r["budget"],
                               ranges=[b["ranges"][len(channels):] for b in r["boxes"]]))
            if coordinates:
                tables[-1]["process_boxes"] = [b["box"] for b in r["boxes"]]
            if n_layers:
                tables[-1]["layer_boxes_nm"] = [b["box"][-n_layers:] for b in r["boxes"]]
        bounds = [[float("inf"),0] for _ in channels]
        grades = []
        integrated = []
        for box in r["boxes"]:
            inside,possible = True,True
            row_bounds = []
            for channel,band,(a,b) in zip(channels,bounds,box["ranges"]):
                lo = a*channel["covered_W"]
                hi = b*channel["covered_W"]+channel["uncovered_W"]
                row_bounds.append([lo,hi])
                band[0],band[1] = min(band[0],lo),max(band[1],hi)
                left,right = channel["limits_W"]
                inside &= left<=lo and hi<=right
                possible &= lo<=right and hi>=left
            if "same_lot" in extra:
                integrated.append(row_bounds)
            grades.append("pass" if inside else "unresolved" if possible else "fail")
        if "same_lot" in extra:
            tables[-1].update(integrated_W=integrated,grades=grades)
        reports.append(dict(model_id=model["id"],materials=sorted(used),budget=r["budget"],
                            decision=_decision(grades),boxes=len(grades),ranges_W=bounds))
    for i,c in enumerate(channels):
        spans = [m["ranges_W"][i] for m in reports]
        c["predicted_W"] = [min(a for a,b in spans),max(b for a,b in spans)] if spans else None
    if export:
        from .process_table import pack
        extra["table"] = pack(system,tables,confirmed,transfer,job["source"],job["kind"])
        if "same_lot" in extra:
            from .process_table import _digest
            data = extra["table"]["data"]
            data["same_lot"] = extra["same_lot"]
            if latent:
                data["latent_axes"] = latent
            extra["table"]["sha256"] = _digest(data)
    return dict(id=name,source=spec["source"],channels=channels,models=reports,**extra,
                decision=_decision([m["decision"] for m in reports]) if confirmed else "unresolved")


def _decision(grades):
    return grades[0] if grades and len(set(grades))==1 else "unresolved"


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
