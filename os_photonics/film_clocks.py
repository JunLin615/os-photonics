"""Join planned clock samples across gates and replay paired charge tests."""
from collections import Counter
from csv import DictReader
from hashlib import sha256
from io import StringIO
from math import isfinite, fsum

from .finite_aperture import _number


def ingest(*, gates, shots, csv_text, source, permission, kind):
    """Offset seconds relative to each nominal gate, keyed by a common shot."""
    if (not permission.strip() or not source.strip() or kind not in ("measured","synthetic")
            or len(gates)<2 or not shots or not isinstance(shots,list) or not isinstance(gates,list)
            or len(set(shots))!=len(shots) or len(set(gates))!=len(gates)
            or any(not k.strip() or k!=k.strip() for k in gates+shots)):
        raise ValueError("identify gates, planned shots and permitted source")
    reader = DictReader(StringIO(csv_text.removeprefix("\ufeff"),newline=""),strict=True)
    if sorted(reader.fieldnames or [])!=["gate","offset_s","shot"]:
        raise ValueError("expected shot,gate,offset_s")
    samples = {k:{} for k in shots}
    for row in reader:
        shot,gate = row["shot"],row["gate"]
        if (None in row or not row["offset_s"] or shot not in samples or gate not in gates
                or gate in samples[shot]):
            raise ValueError("use one offset per planned shot and gate")
        offset = float(row["offset_s"])
        if not isfinite(offset):
            raise ValueError("finite clock offset required")
        samples[shot][gate] = offset
    missing = {k:[g for g in gates if g not in row] for k,row in samples.items()
               if len(row)!=len(gates)}
    complete = [k for k in shots if k not in missing]
    if not complete:
        raise ValueError("no complete clock samples")
    laws = {}
    digest = sha256(csv_text.encode("utf-8")).hexdigest()
    for g in gates:
        counts = Counter(samples[k][g] for k in complete)
        values = sorted(counts)
        laws[g] = dict(source=source+" / "+kind+" / "+digest,offsets_s=values,
                       probabilities=[counts[x]/len(complete) for x in values])
    return dict(source=source,kind=kind,permission=permission,csv_sha256=digest,
                gates=gates,samples=samples,complete=complete,missing=missing,laws=laws)


def replay(*, report, clocks, rules):
    """Pointwise empirical results with worst-case bounds over missing shots."""
    gates = clocks["gates"]
    records = {r["id"]:r for r in report["records"]}
    lot = records[gates[0]]["lot"]
    mesh = report["meshes"][lot]
    if not mesh["nodes"] or not rules:
        raise ValueError("need process nodes and joint charge tests")
    for rule in rules:
        lo,hi = rule["limits_C"]
        w = rule["weights"]
        if (set(rule)!={"limits_C","weights"} or len(w)!=len(gates) or not any(w)
                or not all(map(_number,[lo,hi,*w])) or lo>hi):
            raise ValueError("use finite contrasts and ordered limits")
    complete = clocks["complete"]
    tables = []
    for g in gates:
        record = records[g]
        law = clocks["laws"][g]
        column = report["tables"][g]["comb_nodes"]
        if (record["split"] not in ("blind","system") or record["lot"]!=lot
                or record.get("jitter")!=law or len(column)!=len(mesh["nodes"])):
            raise ValueError("use matched blind or system gates from one lot")
        offsets = law["offsets_s"]
        table = []
        for node in column:
            values = [x["charge_C"] for x in node["samples"]]
            if node["jitter"]!=law or len(values)!=len(offsets) or not all(map(_number,values)):
                raise ValueError("incomplete charge table")
            table.append(dict(zip(offsets,values)))
        tables.append(table)
    nodes = []
    total = len(clocks["samples"])
    for i,node in enumerate(mesh["nodes"]):
        passed = []
        for shot in complete:
            q = [t[i][clocks["samples"][shot][g]] for g,t in zip(gates,tables)]
            if all(r["limits_C"][0]<=fsum(x*y for x,y in zip(q,r["weights"]))<=r["limits_C"][1]
                   for r in rules):
                passed.append(shot)
        n = len(passed)
        nodes.append(dict(node=node,passed=passed,complete_fraction=n/len(complete),
                          planned_fraction=[n/total,(n+total-len(complete))/total]))
    return dict(status="evaluated",study_status=report["status"],lot=lot,labels=mesh["labels"],
                rules=rules,clocks=clocks,nodes=nodes)


def confidence(*, replay, confidence_level, sampling):
    """Simultaneous binomial intervals for predeclared fixed shot classifiers."""
    from scipy.special import betaincinv

    if (sampling != "iid_planned_shots_fixed_rules" or not _number(confidence_level)
            or not 0 < confidence_level < 1 or not replay["nodes"]):
        raise ValueError("require iid planned shots, fixed rules and confidence in (0,1)")
    clocks = replay["clocks"]
    total = len(clocks["samples"])
    missing = len(clocks["missing"])
    complete = set(clocks["complete"])
    if (not complete or total != missing + len(complete)
            or complete != set(clocks["samples"]) - clocks["missing"].keys()):
        raise ValueError("inconsistent planned shots")
    tail = (1-confidence_level)/(2*len(replay["nodes"]))

    def lower(count):
        return float(betaincinv(count,total-count+1,tail)) if count else 0.

    intervals = []
    for row in replay["nodes"]:
        passed = set(row["passed"])
        if len(passed)!=len(row["passed"]) or not passed <= complete:
            raise ValueError("passes must be distinct complete shots")
        # Invert one tail for definite successes and one for definite failures.
        # The latent count always lies between the two extreme completions.
        k = len(passed)
        bounds = [lower(k),1-lower(total-k-missing)]
        intervals.append(dict(node=row["node"],definite_pass=k,unknown=missing,
                              planned_fraction=row["planned_fraction"],population_interval=bounds))
    return dict(status="conditional",method="Clopper-Pearson / Bonferroni",
                study_status=replay["study_status"],sampling=sampling,
                confidence_level=confidence_level,tail_probability=tail,planned=total,
                csv_sha256=clocks["csv_sha256"],lot=replay["lot"],labels=replay["labels"],
                rules=replay["rules"],nodes=intervals)
