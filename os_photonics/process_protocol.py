"""Independent calibration files and blind follow-up choices for process_lots."""
import csv
from fractions import Fraction
from itertools import combinations
from math import fsum, isfinite

from .coating_manifest import _rows, _digest


def _file(file, columns, optional_angle=False):
    if (not isinstance(file,dict) or set(file)!={"kind","source","text"}
            or file["kind"] not in ("synthetic","measured")
            or not isinstance(file["source"],str) or not file["source"].strip()):
        raise ValueError("cite calibration file source and kind")
    if optional_angle and isinstance(file["text"],str):
        header = next(csv.reader(file["text"].removeprefix("\ufeff").splitlines()),[])
        if "angle_deg" in header:
            columns += ",angle_deg"
    rows = list(_rows(file["text"],columns))
    if not rows:
        raise ValueError("empty calibration file")
    return rows, dict(kind=file["kind"],source=file["source"],sha256=_digest(file["text"]),lines={})


def certificates(file):
    rows, evidence = _file(file,"standard,min_fraction,max_fraction")
    records = []
    for line,item in rows:
        name = item["standard"]
        if not name.strip() or name in evidence["lines"]:
            raise ValueError(f"invalid standard at line {line}")
        evidence["lines"][name] = line
        records.append(dict(id=name,source=file["source"],certified=True,
                            fraction=[float(item[k]) for k in ("min_fraction","max_fraction")]))
    return records,evidence


def profiles(job,file,*,system=False):
    """Expand integrated spectral bins or joint wavelength/incidence samples."""
    rows,evidence = _file(file,"profile,wavelength_nm,weight,relative_response",optional_angle=True)
    joint = "angle_deg" in rows[0][1]
    if joint:
        evidence["joint_angle"] = True
    spectra = {}
    for line,item in rows:
        name = item["profile"]
        wave,weight = float(item["wavelength_nm"]),float(item["weight"])
        angle = float(item["angle_deg"]) if joint else None
        bins = spectra.setdefault(name,{})
        if (not name.strip() or not isfinite(wave) or wave<=0 or (wave,angle) in bins
                or (joint and not abs(angle)<90) or not isfinite(weight) or weight<=0):
            raise ValueError(f"invalid spectral bin at line {line}")
        evidence["lines"].setdefault(name,[]).append(line)
        sample = bins[wave,angle] = dict(wavelength_nm=wave,weight=weight)
        if joint:
            sample["angle_deg"] = angle
        if item["relative_response"]:
            sample["relative_response"] = float(item["relative_response"])
    expanded,used = [],{}
    for row in job["rows"]:
        if "profile" not in row:
            expanded.append(row)
            continue
        row = row.copy()
        name = row.pop("profile")
        if name not in spectra or (not system and row["role"] not in ("observe","prospective","target")):
            raise ValueError("use a declared profile for a measurement or power target")
        samples = spectra[name].values()
        if (system or row["role"]=="target") and any("relative_response" in s for s in samples):
            raise ValueError("a beam profile must not include a meter response slope")
        total = fsum(s["weight"] for s in samples) if system else 1
        field = "power_W" if system else "weight"
        rays = []
        for ray in row["samples"]:
            if (ray.keys() & {"wavelength_nm","relative_response"} or joint==("angle_deg" in ray)
                    or type(ray.get(field)) not in (float,int) or (system and "weight" in ray)):
                raise ValueError("give beam strength and specify each wavelength and angle only once")
            for sample in samples:
                result = {**ray,**sample}
                result[field] = (result.pop("weight")/total)*ray[field]
                rays.append(result)
        used[row["id"]] = name
        expanded.append(dict(row,samples=rays))
    if set(used.values())!=set(spectra):
        raise ValueError("unused spectral profile")
    return dict(job,rows=expanded),dict(evidence,rows=used)


def queries(options,budget,meters,lots,rows,*,post=False):
    if (not meters or not 1<=len(options)<=12 or type(budget)!=int or budget<0):
        raise ValueError("provide shared meters, 1..12 options and nonnegative integer budget")
    ids = set()
    result = []
    for opt in options:
        if (set(opt)!={"id","cost","error_counts","instrument","time_s","row","lot"}
                or not isinstance(opt["id"],str) or not opt["id"].strip() or opt["id"] in ids
                or type(opt["cost"])!=int or opt["cost"]<=0
                or opt["row"] not in rows
                or opt["instrument"] not in {m["id"] for m in meters}
                or opt["lot"] not in {lot["id"] for lot in lots if post or lot["role"]=="holdout"}
                or any(type(opt[k]) not in (float,int) or not isfinite(opt[k]) for k in ("time_s","error_counts"))
                or opt["error_counts"]<0):
            raise ValueError("invalid count option")
        ids.add(opt["id"])
        result.append({k:opt[k] for k in ("instrument","time_s","row","lot")})
    return result


def choose(options,budget,retained,*,pairs=None,system_weights=None):
    """Exact maximum coverage over options, using closed count intervals."""
    if pairs is None:
        pairs = list(combinations([m["id"] for m in retained],2))
    # plan_counts groups conflicts by system, so contiguous runs fit into
    # compact masks even for tens of thousands of pairs.
    runs = []
    if system_weights is not None:
        from itertools import groupby
        start = 0
        for system,group in groupby(pairs,key=lambda pair:pair[2]):
            size = sum(1 for _ in group)
            runs.append((((1<<size)-1)<<start,system_weights[system]))
            start += size

    def value(mask):
        if system_weights is None:
            return bin(mask).count("1")
        return sum(bin(mask & block).count("1")*weight for block,weight in runs)

    coverage,entries = [],[]
    for i,opt in enumerate(options):
        predictions = {m["id"]:m["option_counts"][i] for m in retained}
        bands = {k:v["counts"] for k,v in predictions.items()}
        mask = 0
        if bands and all(bands.values()):
            for j,(a,b,*_) in enumerate(pairs):
                if any(Fraction(bands[x][1])+2*Fraction(opt["error_counts"]) < Fraction(bands[y][0])
                       for x,y in ((a,b),(b,a))):
                    mask |= 1<<j
        coverage.append(mask)
        entries.append(dict(opt,predictions=predictions,separated=bin(mask).count("1")))
        if system_weights is not None:
            entries[-1]["separated_weight"] = value(mask)
    best = (0,0,0)
    selected,covered = [],0
    for subset in range(1,1<<len(options)):
        picks = [i for i in range(len(options)) if subset>>i&1]
        cost = sum(options[i]["cost"] for i in picks)
        if cost>budget:
            continue
        mask = 0
        for i in picks:
            mask |= coverage[i]
        score = value(mask),-cost,-len(picks)
        if score>best:
            best = score
            selected,covered = [options[i]["id"] for i in picks],mask
    weights = {} if system_weights is None else dict(system_weights=dict(system_weights),
        total_weight=value((1<<len(pairs))-1),separated_weight=best[0])
    return dict(options=entries,budget=budget,selected=selected,cost=-best[1],separated=bin(covered).count("1"),**weights,
                remaining=[list(pair) for i,pair in enumerate(pairs) if not covered>>i&1])


def followup(file,options,lots,evidence,repeats):
    """Link a separate acquisition to its declared meter, lot, time and error."""
    if not options or "holdout" not in evidence:
        raise ValueError("followup requires count options and a separate holdout file")
    rows,source = _file(file,"acquisition,option,instrument,time_s,lot,row,counts,error_counts")
    seen = {name for field in ("fit","holdout","standards")
            for name in evidence.get(field,{}).get("lines",{})}
    roster = {opt["id"]:opt for opt in options}
    held = {lot["id"]:lot["readings"] for lot in lots if lot["role"]=="holdout"}
    acquired = {}
    for line,row in rows:
        key,name = row["acquisition"],row["option"]
        if not key.strip() or key in seen or name not in roster or name in acquired:
            raise ValueError(f"invalid followup acquisition at line {line}")
        opt = roster[name]
        if (any(row[k]!=opt[k] for k in ("instrument","lot","row"))
                or float(row["time_s"])!=opt["time_s"]
                or not 0<=float(row["error_counts"])<=opt["error_counts"]
                or not isfinite(float(row["counts"]))):
            raise ValueError(f"followup outside declared option at line {line}")
        seen.add(key)
        source["lines"][key] = line
        acquired[name] = key
        values = held[row["lot"]]
        sample = dict(instrument=row["instrument"],time_s=opt["time_s"],
                      counts=float(row["counts"]),error_counts=float(row["error_counts"]))
        if row["row"] in values:
            repeats.setdefault((row["lot"],row["row"]),[]).append(sample)
        else:
            values[row["row"]] = sample
    evidence["followup"] = dict(source,acquired=acquired)
    return acquired


def merge_profiles(reports,models,plan_only):
    """One unknown line scan, fixed across all acquisitions for each hypothesis."""
    def status(values):
        return next(s for s in ("feasible","possible","excluded") if s in values)

    def envelope(rows):
        estimates = []
        for predictions in zip(*rows):
            first = predictions[0]
            query = {k:first[k] for k in ("row","lot","instrument","time_s")}
            spans = [p["counts"] for p in predictions]
            if all(spans):
                estimates.append(dict(query,counts=[min(v[0] for v in spans),max(v[1] for v in spans)]))
            else:
                missing = next(p for p in predictions if p["counts"] is None)
                estimates.append(dict(missing))
        return estimates

    grouped = {model["id"]:{} for model in models}
    for report in reports:
        grouped[report["id"]][report["profile_id"]] = report
    out = []
    for model in models:
        variants = grouped[model["id"]]
        training = [v for v in variants.values() if v["status"]!="excluded"]
        summary = dict(id=model["id"],source=model["source"],profiles=variants,
                       status=status([v["status"] for v in variants.values()]),shared_joint=None,
                       retained_profiles=[v["profile_id"] for v in training])
        if training:
            if not plan_only:
                summary["shared_joint"] = dict(status=status([v["shared_joint"]["status"] for v in training]))
            for key in ("option_counts","blind_counts"):
                if key in training[0]:
                    summary[key] = envelope([v[key] for v in training])
        out.append(summary)
    return out


def blend(results, mixture, lot_count):
    """Keep each normalized instrument response on the identical optical cell."""
    from itertools import islice
    while True:
        block = list(islice(results,len(mixture)*lot_count))
        if not block:
            return
        for i in range(lot_count):
            cases = [r["result"] for r in block[i::lot_count]]
            base = cases[0]
            # All raw count rows enter the optical kernel unconstrained.
            # Targets are independent of the instrument mixture.
            for case in cases[1:]:
                if (case["row_ids"]!=base["row_ids"] or
                        [b["box"] for b in case["boxes"]]!=[b["box"] for b in base["boxes"]]):
                    raise ValueError("line scans must share the same optical partition")
            for boxes in zip(*(case["boxes"] for case in cases)):
                cell = boxes[0]
                cell["profiles"] = {name:b["ranges"] for name,b in zip(mixture,boxes)}
                cell["ranges"] = [[min(a for a,b in spans),max(b for a,b in spans)]
                                  for spans in zip(*(b["ranges"] for b in boxes))]
            yield dict(result=base)
