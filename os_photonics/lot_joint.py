"""Shared calibration rows across references, product exposures and spectral shapes."""
from fractions import Fraction as Q
from math import isfinite

from .detector_csv import calibrate


def _sum(*terms):
    out = {}
    for scale, coefficients in terms:
        for name, x in coefficients.items():
            out[name] = out.get(name, 0) + scale*x
    return {name: x for name, x in out.items() if x}


def _point(edges, project=None):
    """Fourier-Motzkin feasibility with open faces and rational back substitution."""
    active = {}
    for terms, limit, strict in edges:
        terms = {k: v for k, v in terms.items() if v}
        if not terms:
            if limit < 0 or (strict and limit == 0):
                return None
            continue
        scale = abs(terms[min(terms)])
        key = tuple(sorted((k, Q(v)/scale) for k, v in terms.items()))
        bound = Q(limit)/scale, not strict
        if key not in active or bound < active[key]:
            active[key] = bound
    if not active:
        return {}
    counts = {}
    for row in active:
        for k, v in row:
            counts.setdefault(k, [0, 0])[v > 0] += 1
    k = min(counts, key=lambda n: (n == project, counts[n][0]*counts[n][1], n))
    lower, upper, rest = [], [], []
    for row, (limit, closed) in active.items():
        a = dict(row)
        v = a.pop(k, 0)
        if v:
            (lower if v < 0 else upper).append((_sum((1/abs(v), a)), limit/abs(v), not closed))
        else:
            rest.append((a, limit, not closed))
    if project == k:  # Only used on feasible closed calibration domains.
        return [str(-min(x for _, x, _ in lower)), str(min(x for _, x, _ in upper))]
    rest.extend((_sum((1, a), (1, b)), x+y, s or t)
                for a, x, s in lower for b, y, t in upper)
    p = _point(rest, project)
    if project is not None:
        return p
    if p is None:
        return None

    def cap(bounds):
        return min(x-sum(v*p[j] for j, v in a.items()) for a, x, _ in bounds)

    # Every variable here is bounded by the calibration protocol.
    p[k] = (cap(upper)-cap(lower))/2
    return p


def _read(spec):
    options = dict(spec)
    text = options.pop("text")
    return calibrate(text.encode("utf-8"), **options)["response_table"]


def _key(row):
    return row["wavelength_nm"], row["angle_deg"], row["polarization"]


def _mix(values, shapes):
    if (not isinstance(values, dict) or values.keys() != shapes.keys()
            or any(type(v) not in (int, float) or not isfinite(v) or v < 0 for v in values.values())
            or not any(values.values())):
        raise ValueError("supply nonnegative relative weights for all shapes")
    scale = sum(map(Q, values.values()))
    return {k: Q(v)/scale for k, v in values.items()}


def _calibration(shapes, drift_A, references, *, mixtures=None, endpoint_groups=None):
    # z = weight * row response has linear bounds even when the row is uncertain.
    weights = {name: "w"+str(i) for i, name in enumerate(shapes)}
    total = {k: 1 for k in weights.values()}
    dark = {"dark": 1}
    edges = [(dark, drift_A[1], False), ({"dark": -1}, -Q(drift_A[0]), False)]
    if mixtures is None:
        edges[:0] = [(total, 1, False), (_sum((-1, total)), -1, False)]
    original, values, labels = set(), {}, {}
    # Prescribed mixtures keep the joint problem linear. Each e is the
    # fractional position inside a response interval, shared across exposures.
    errors = {}
    for name, files in shapes.items():
        w = weights[name]
        if mixtures is None:
            edges.append(({w: -1}, 0, False))
        for band, spec in files.items():
            table = _read(spec)
            digest = table["raw_sha256"]
            if mixtures is not None and not any(m[name] for m in mixtures.values()):
                original.add(digest)
                continue
            original.add(digest)
            for row in table["rows"]:
                key = _key(row)
                q = row["responsivity_A_per_W"]
                lo, hi = map(Q, q if isinstance(q, list) else [q, q])
                if mixtures is not None:
                    identity = (name, spec["instrument"], spec["dark_A"], digest, row["line"])
                    if lo != hi:
                        token = identity[1:] if endpoint_groups is None else (
                            endpoint_groups[name], spec["instrument"], spec["dark_A"], key)
                        e = errors.setdefault(token, "e"+str(len(errors)))
                        edges.extend([({e: 1}, 1, False), ({e: -1}, 0, False)])
                        labels[identity] = (e, lo, hi)
                    for unit, mix in mixtures.items():
                        if mix[name]:
                            term = {"one": mix[name]*lo}
                            if lo != hi:
                                term[e] = mix[name]*(hi-lo)
                            values.setdefault((unit, band, key), []).append(term)
                    continue
                if lo == hi:
                    term = {w: lo}
                else:
                    identity = (name, spec["instrument"], spec["dark_A"], digest, row["line"])
                    z = labels.setdefault(identity, "z"+str(len(labels)))
                    edges.extend([({z: 1, w: -hi}, 0, False), ({z: -1, w: lo}, 0, False)])
                    term = {z: 1}
                values.setdefault((band, key), []).append(term)
    curves = {key: _sum(*[(1, t) for t in terms]) for key, terms in values.items()
              if len(terms) == len(shapes)}
    if mixtures is not None:
        edges.extend([({"one": 1}, 1, False), ({"one": -1}, -1, False)])
        curves = {unit: {} for unit in mixtures}
        for (unit, band, key), terms in values.items():
            if len(terms) == sum(v > 0 for v in mixtures[unit].values()):
                curves[unit][band, key] = _sum(*[(1, t) for t in terms])
    evidence = dict(inputs={}, gaps=[], matches=[])
    if references is not None:
        files = shapes["baseline"]
        if not isinstance(references, dict) or not references or not references.keys() <= files.keys():
            raise ValueError("supply independent references for known detector bands")
        for band, spec in references.items():
            if any(spec[k] != files[band][k] for k in ("instrument","kind","dark_A","saturation_A")):
                raise ValueError("match meter, kind, dark and saturation")
            table = _read(spec)
            if table["raw_sha256"] in original:
                raise ValueError("cannot reuse calibration as independent reference")
            evidence["inputs"][band] = dict(source=spec["source"], raw_sha256=table["raw_sha256"])
            evidence["gaps"].extend(dict(band=band, **r) for r in table["rejected"])
            for r in table["rows"]:
                q = (curves if mixtures is None else curves[None]).get((band, _key(r)))
                if q is None:
                    evidence["gaps"].append(dict(band=band, reason="missing_endpoint", **r))
                    continue
                p, dp = Q(r["reference_W"]), Q(r.get("abs_error_W", 0))
                i, di = Q(r["raw_A"])-Q(spec["dark_A"]), Q(r.get("abs_error_A", 0))
                edges.extend([(_sum((p-dp, q), (1, dark)), i+di, False),
                              (_sum((-p-dp, q), (-1, dark)), di-i, False)])
                evidence["matches"].append(dict(band=band, line=r["line"]))
    return edges, curves, evidence, weights, labels


def _inverse(shapes, drift_A, units, unit_references):
    """Give every part its own simplex and share only the dark offset."""
    names = [u["id"] for u in units]
    if not isinstance(unit_references, dict) or not unit_references.keys() <= set(names):
        raise ValueError("supply a mapping of unit ids to independent references")
    domain, curves, weights = [], {}, {}
    evidence = dict(inputs={}, matches=[], gaps=[])
    seen = set()
    for i, name in enumerate(names):
        refs = unit_references.get(name)
        if refs is None and name in unit_references:
            raise ValueError("omit units without independent references")
        edges, response, data, symbols, labels = _calibration(shapes, drift_A, refs)
        if labels:
            raise ValueError("unknown per-unit mixtures require fixed endpoint responses")
        for entry in data["inputs"].values():
            if entry["raw_sha256"] in seen:
                raise ValueError("cannot reuse an independent reference exposure")
            seen.add(entry["raw_sha256"])
        evidence["inputs"][name] = data["inputs"]
        for field in ("matches", "gaps"):
            evidence[field].extend(dict(unit=name, **item) for item in data[field])

        def local(key):
            return key if key == "dark" else f"{i}:{key}"

        weights[name] = {k: local(v) for k, v in symbols.items()}
        domain.extend(({local(k): x for k, x in a.items()}, b, strict) for a,b,strict in edges)
        curves[name] = {key: {local(k): x for k, x in a.items()} for key, a in response.items()}
    return domain, curves, evidence, weights


def _candidate(check, product, settings, curves):
    grades = [v for k, v in check["grades"].items() if k != "receiver"]
    edges = []
    for band in product["bands"]:
        grades.append(band.get("power_status", band["status"]))
        if "detector" not in band:
            continue
        meter = band["detector"]
        held = meter.get("holdout", {})
        if held.get("saturated"):
            grades.append("fail")
            continue
        rays = [r for r in meter["samples"] if r["output_W"]]
        if band["uncovered_W"] or any((band["id"], _key(r)) not in curves for r in rays):
            grades.append("unresolved")
            continue
        signal = _sum(*[(Q(r["output_W"]), curves[band["id"], _key(r)]) for r in rays])
        config = settings[band["id"]]
        if "min_A" in config:
            edges.append((_sum((-1, signal)), -Q(config["min_A"]), False))
        if "max_A" in config:
            edges.append((signal, Q(config["max_A"]), False))
        raw = dict(signal, dark=1)
        dark = Q(meter["dark_A"])
        edges.append((raw, Q(meter["saturation_A"])-dark, True))
        if held:
            i, di = Q(held["raw_A"])-dark, Q(held["tolerance_A"])
            edges.extend([(raw, i+di, False), (_sum((-1, raw)), di-i, False)])
    if "fail" in grades:
        return -1, []
    return (0 if set(grades)-{"pass", "ungraded"} else 1), edges


def _regions(tests, domain, point, grades=()):
    """Partition by the first failed condition of each retained candidate."""
    if not tests:
        yield point, grades
        return
    grade, edges = tests[0]
    for a, b, strict in edges:
        opposite = (_sum((-1, a)), -b, not strict)
        failed = domain + [opposite]
        witness = _point(failed)
        if witness is not None:
            yield from _regions(tests[1:], failed, witness, grades+(-1,))
        domain = domain + [(a, b, strict)]
        point = _point(domain)
        if point is None:
            return
    yield from _regions(tests[1:], domain, point, grades+(grade,))


def assess(report, protocol, shapes, *, source, drift_A, references=None,
           unit_weights=None, reference_weights=None, endpoint_groups=None, unit_references=None):
    files = shapes["baseline"]
    settings = {b["id"]: b.get("detector", {}) for b in protocol["receiver"]["bands"]
                if "detector" in b or b["id"] in files}
    if (not isinstance(source, str) or not source.strip() or not isinstance(drift_A, list)
            or len(drift_A) != 2 or not all(type(x) in (float,int) and isfinite(x) for x in drift_A)
            or drift_A[0] > drift_A[1] or settings.keys() != files.keys()
            or any(Q(f["dark_A"])+Q(drift_A[0]) < 0 for f in files.values())):
        raise ValueError("identify calibration files and a valid dark drift interval in A")
    mixtures = None
    if unit_weights is not None:
        if (not isinstance(unit_weights, dict) or unit_weights.keys() != {u["id"] for u in report["units"]}
                or (references is None) != (reference_weights is None)):
            raise ValueError("give mixtures for the roster and for any independent reference")
        mixtures = {u: _mix(v, shapes) for u, v in unit_weights.items()}
        if references is not None:
            mixtures[None] = _mix(reference_weights, shapes)
    elif reference_weights is not None or endpoint_groups is not None:
        raise ValueError("reference_weights and endpoint_groups require unit_weights")
    if endpoint_groups is not None and (not isinstance(endpoint_groups, dict)
            or endpoint_groups.keys() != shapes.keys()
            or not all(isinstance(v, str) and v.strip() for v in endpoint_groups.values())):
        raise ValueError("name one endpoint group per shape")
    inverse = unit_references is not None
    if inverse:
        if mixtures is not None or references is not None:
            raise ValueError("choose unit_references without fixed mixtures or global references")
        domain, curves, evidence, weights = _inverse(shapes, drift_A, report["units"], unit_references)
    else:
        domain, curves, evidence, weights, labels = _calibration(
            shapes, drift_A, references, mixtures=mixtures, endpoint_groups=endpoint_groups)
    point = _point(domain)
    info = dict(source=source, drift_A=drift_A, shared_rows=True, regions=0)
    report["continuous"] = info
    units = report["units"]
    if inverse or references is not None:
        info["references"] = evidence
        evidence["status"] = ("inconsistent" if point is None else "unresolved"
                              if evidence["gaps"] else "compatible")
    if point is None or evidence["gaps"]:
        report.update(status="unresolved", pass_count=[0, len(units)])
        for unit in units:
            unit["status"] = "unresolved"
        return report

    if inverse:
        info["weight_ranges"] = {u: {k: _point(domain, v) for k,v in row.items()}
                                 for u,row in weights.items()}
        info["drift_range_A"] = _point(domain, "dark")

    def describe(p):
        if inverse:
            return dict(drift_A=str(p["dark"]), units={
                u: dict(weights={k: str(p[v]) for k,v in row.items()}, weighted_rows=[])
                for u,row in weights.items()})
        if mixtures is not None:
            def at(mix):
                return dict(weights={k: str(v) for k, v in mix.items()}, weighted_rows=[
                    dict(shape=name, instrument=meter, dark_A=dark, raw_sha256=digest, line=line,
                         weighted_A_per_W=str(mix[name]*(lo+p[e]*(hi-lo))))
                    for (name,meter,dark,digest,line),(e,lo,hi) in labels.items() if mix[name]])
            out = dict(drift_A=str(p["dark"]), units={u: at(m) for u,m in mixtures.items() if u is not None})
            if None in mixtures:
                out["reference"] = at(mixtures[None])
            return out
        return dict(weights={name: str(p[w]) for name,w in weights.items()}, drift_A=str(p["dark"]),
                    weighted_rows=[dict(shape=name, instrument=meter, dark_A=dark, raw_sha256=digest,
                                        line=line, weighted_A_per_W=str(p[z]))
                                   for (name,meter,dark,digest,line),z in labels.items()])

    tests, spans = [], []
    for unit in report["shapes"]["baseline"]["units"]:
        case = unit.get("report")
        start = len(tests)
        if not case or not case["checks"] or unit["reason"] == "repeated_unit_spectrum":
            tests.append((0, []))
        else:
            for check, product in zip(case["checks"], case["batch"]["result"]["products"]):
                grade, edges = _candidate(check, product, settings,
                                          curves if mixtures is None and not inverse else curves[unit["id"]])
                tests.append((min(0, grade) if unit.get("missing_holdouts") else grade, edges))
        spans.append(slice(start, len(tests)))
    outcomes = [set() for _ in units]
    low, high = len(units)+1, -1
    for witness, grades in _regions(tests, domain, point):
        info["regions"] += 1
        definite = possible = 0
        for states, span in zip(outcomes, spans):
            group = grades[span]
            definite += min(group) == 1
            possible += max(group) >= 0
            states.add("pass" if min(group) == 1 else "fail" if max(group) < 0 else "unresolved")
        if definite < low:
            low, info["minimum_at"] = definite, describe(witness)
        if possible > high:
            high, info["maximum_at"] = possible, describe(witness)
    for unit, states in zip(units, outcomes):
        unit["status"] = next(iter(states)) if len(states) == 1 else "unresolved"
    need = report["min_pass"]
    report.update(pass_count=[low,high], status="pass" if low >= need else "fail" if high < need else "unresolved")
    return report
