"""Common convex detector response and additive post-calibration dark drift."""
from fractions import Fraction as Q
from itertools import combinations
from math import isfinite


def _cells(points):
    ordered = sorted(points)
    yield from ordered
    for a, b in zip(ordered, ordered[1:]):
        yield (a+b)/2


def _samples(edges, low, high):
    # A vertical slice at each vertex and in each open strip catches edges
    # and isolated feasible points too. Edges are a*x + b*y <= c or < c.
    xs = {Q(0), Q(1)}
    lines = {(Q(0), low), (Q(0), high)}
    for a, b, c, _ in edges:
        if b:
            lines.add((-a/b, c/b))
        elif a and 0 <= c/a <= 1:
            xs.add(c/a)
    for (m, q), (n, r) in combinations(lines, 2):
        if m != n:
            x = (r-q)/(m-n)
            if 0 <= x <= 1 and low <= m*x+q <= high:
                xs.add(x)
    for x in _cells(xs):
        ys = {m*x+q for m, q in lines}
        for y in _cells({z for z in ys if low <= z <= high}):
            yield x, y


def _le(left, right, strict=False):
    """Compare two affine triples (intercept, blend slope, dark slope)."""
    return left[1]-right[1], left[2]-right[2], right[0]-left[0], strict


def _candidate(check, product, other, settings):
    grades = [v for k, v in check["grades"].items() if k != "receiver"]
    robust, possible = set(), set()
    for left, right in zip(product["bands"], other["bands"]):
        grades.append(left.get("power_status", left["status"]))
        if "detector" not in left:
            continue
        meter, alt = left["detector"], right["detector"]
        if any(d["current_A"][1] is None or d["missing_W"] for d in (meter, alt)):
            grades.append("unresolved")
            continue
        low, high = [(Q(a), Q(b)-Q(a), 0) for a, b in zip(meter["current_A"], alt["current_A"])]
        config = settings[left["id"]]
        floors, ceilings = [], []
        if "min_A" in config:
            floors.append((Q(config["min_A"]), 0, 0))
        if "max_A" in config:
            ceilings.append(((Q(config["max_A"]), 0, 0), False))
        dark = Q(meter.get("dark_A", 0))
        if "saturation_A" in meter:
            ceilings.append(((Q(meter["saturation_A"])-dark, 0, -1), True))
        if "holdout" in meter:
            held = meter["holdout"]
            if held.get("saturated"):
                grades.append("fail")
            else:
                signal = Q(held["raw_A"]) - dark
                tol = Q(held["tolerance_A"])
                floors.append((signal-tol, 0, -1))
                ceilings.append(((signal+tol, 0, -1), False))
        # A guarantee needs containment. Possibility needs one signal
        # simultaneously meeting every floor and ceiling in this band.
        robust.update(_le(floor, low) for floor in floors)
        robust.update(_le(high, ceiling, strict) for ceiling, strict in ceilings)
        possible.update(_le(floor, high) for floor in floors)
        possible.update(_le(low, ceiling, strict) for ceiling, strict in ceilings)
        if low != high:
            possible.update(_le(floor, ceiling, strict)
                            for floor in floors for ceiling, strict in ceilings)
    if "fail" in grades:
        return -1, set(), set()
    return (0 if set(grades) - {"pass", "ungraded"} else 1), robust, possible


def _units(base, alt, settings):
    for unit, end in zip(base["units"], alt["units"]):
        report = unit.get("report")
        if not report or not report["checks"] or unit["reason"] == "repeated_unit_spectrum":
            yield [(0, set(), set())]
            continue
        candidates = []
        for check, left, right in zip(report["checks"], report["batch"]["result"]["products"],
                                      end["report"]["batch"]["result"]["products"]):
            if left["id"] != right["id"]:
                raise ValueError("mismatched optical candidates")
            grade, robust, possible = _candidate(check, left, right, settings)
            candidates.append((min(grade, 0) if unit.get("missing_holdouts") else grade, robust, possible))
        yield candidates


def _references(files, endpoint, references):
    from .detector_csv import calibrate

    def read(spec):
        options = dict(spec)
        return calibrate(options.pop("text").encode("utf-8"), **options)["response_table"]

    def key(row):
        return row["wavelength_nm"], row["angle_deg"], row["polarization"]

    if not isinstance(references, dict) or not references or not references.keys() <= files.keys():
        raise ValueError("supply independent references for known detector bands")
    pairs = {band: (read(spec), read(endpoint[band])) for band, spec in files.items()}
    original = {table["raw_sha256"] for pair in pairs.values() for table in pair}
    edges, gaps, matches, inputs = [], [], [], {}
    for band, spec in references.items():
        if any(files[band][k] != spec[k] for k in ("instrument", "kind", "dark_A", "saturation_A")):
            raise ValueError("match reference meter, kind, baseline dark and saturation")
        held = read(spec)
        if held["raw_sha256"] in original:
            raise ValueError("cannot reuse a response file as an independent reference")
        inputs[band] = dict(source=spec["source"], raw_sha256=held["raw_sha256"])
        gaps.extend(dict(band=band, **r) for r in held["rejected"])
        tables = [{key(r): r["responsivity_A_per_W"] for r in t["rows"]} for t in pairs[band]]
        for r in held["rows"]:
            a, b = [t.get(key(r)) for t in tables]
            if a is None or b is None:
                gaps.append(dict(band=band, reason="missing_endpoint", **r))
                continue
            matches.append(dict(band=band, line=r["line"], endpoints_A_per_W=[a,b]))
            p, dp = Q(r["reference_W"]), Q(r.get("abs_error_W", 0))
            signal = Q(r["raw_A"]) - Q(spec["dark_A"])
            tol = Q(r.get("abs_error_A", 0))
            al, ah = map(Q, a if isinstance(a, list) else [a,a])
            bl, bh = map(Q, b if isinstance(b, list) else [b,b])
            # For this exposure some reference power must agree with raw amperes.
            edges.extend([((bl-al)*(p-dp), 1, signal+tol-al*(p-dp), False),
                          ((ah-bh)*(p+dp), -1, ah*(p+dp)-signal+tol, False)])
    return edges, dict(inputs=inputs, gaps=gaps, matches=matches)


def assess(report, protocol, endpoint, *, source, drift_A, references=None):
    if (not isinstance(source, str) or not source.strip() or not isinstance(drift_A, list)
            or len(drift_A) != 2 or not all(type(x) in (float, int) and isfinite(x) for x in drift_A)
            or drift_A[0] > drift_A[1] or len(report.get("shapes", {})) != 2):
        raise ValueError("supply one alternative curve and a named closed dark drift interval in A")
    low, high = map(Q, drift_A)
    files = protocol["detector_files"]
    settings = {b["id"]: b.get("detector", {}) for b in protocol["receiver"]["bands"]
                if "detector" in b or b["id"] in files}
    if files.keys() != settings.keys() or any(Q(f["dark_A"])+low < 0 for f in files.values()):
        raise ValueError("all detectors need calibration files and nonnegative shifted dark currents")
    base, alt = report["shapes"].values()
    groups = list(_units(base, alt, settings))
    constraints = {edge for group in groups for _, inner, outer in group for edge in inner | outer}
    refs, evidence = ([], {}) if references is None else _references(files, endpoint, references)
    constraints.update(refs)
    worst, best = len(groups)+1, -1
    outcomes = [set() for _ in groups]
    cells = 0
    for x, y in _samples(constraints, low, high):
        cells += 1
        accepted = {e for e in constraints for a, b, c, strict in [e]
                    if a*x+b*y < c or (not strict and a*x+b*y == c)}
        if not accepted.issuperset(refs):
            continue
        definite = possible = 0
        for states, group in zip(outcomes, groups):
            grades = [grade if inner <= accepted else 0 if outer <= accepted else -1
                      for grade, inner, outer in group]
            definite += min(grades) == 1
            possible += max(grades) >= 0
            states.add("pass" if min(grades) == 1 else "fail" if max(grades) == -1 else "unresolved")
        if definite < worst:
            worst, minimum_at = definite, dict(blend=str(x), drift_A=str(y))
        if possible > best:
            best, maximum_at = possible, dict(blend=str(x), drift_A=str(y))
    if best < 0 or evidence.get("gaps"):
        for unit in report["units"]:
            unit["status"] = "unresolved"
        evidence["status"] = "inconsistent" if best < 0 else "unresolved"
        report.update(pass_count=[0, len(groups)], status="unresolved",
                      continuous=dict(source=source, drift_A=drift_A, samples=cells, references=evidence))
        return report
    bounded = (any(inner != outer for group in groups for _, inner, outer in group)
               or any(isinstance(q, list) for row in evidence.get("matches", [])
                      for q in row["endpoints_A_per_W"]))
    if evidence:
        evidence["status"] = "outer_only" if bounded else "compatible"
    for unit, states in zip(report["units"], outcomes):
        unit["status"] = next(iter(states)) if len(states) == 1 else "unresolved"
    need = report["min_pass"]
    report.update(pass_count=[worst, best],
                  status="pass" if worst >= need else "fail" if best < need else "unresolved",
                  continuous=dict(source=source, drift_A=drift_A, samples=cells,
                                  minimum_at=minimum_at, maximum_at=maximum_at))
    if bounded:
        report["continuous"]["current_bounds"] = "independent_envelopes"
    if evidence:
        report["continuous"]["references"] = evidence
    return report
