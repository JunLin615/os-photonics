"""Screen shared deposition hypotheses against independent current intervals."""
import csv
from io import StringIO
from math import isfinite


def records(*, text, columns, unit, source, kind, delimiter=","):
    """Read long-form deposition records. Blank currents are missing observations."""
    factor = {"A": 1., "mA": 1e-3, "uA": 1e-6, "nA": 1e-9}[unit]
    keys = {"id", "split", "setup", "current", "tolerance"}
    if set(columns) != keys or len(set(columns.values())) != len(keys):
        raise ValueError("map five distinct columns")
    if not source.strip() or kind not in ("synthetic", "measured"):
        raise ValueError("supply source and data kind")
    reader = csv.DictReader(StringIO(text), delimiter=delimiter, strict=True)
    header = reader.fieldnames or []
    if len(header) != len(set(header)) or not set(columns.values()) <= set(header):
        raise ValueError("ambiguous or missing headers")
    data = []
    seen = set()
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("ragged record")
        values = {key: row[field].strip() for key, field in columns.items()}
        name = values["id"]
        if (not name or name in seen or not values["setup"]
                or values["split"] not in ("product", "witness")):
            raise ValueError("check record identity, split and setup")
        seen.add(name)
        value = float(values["current"])*factor if values["current"] else None
        tol = float(values["tolerance"])*factor
        if not isfinite(tol) or tol < 0 or (value is not None and not isfinite(value)):
            raise ValueError("invalid reading or absolute tolerance")
        data.append(dict(id=name, split=values["split"], setup=values["setup"],
                         current_A=value, tolerance_A=tol, source=source, kind=kind,
                         line=reader.line_num))
    return data


def _compare(prediction, low, high, margin):
    bounds = prediction["current_range_A"]
    if bounds is None or low is None:
        return "unknown"
    pad = margin*prediction["calibration_sigma_upper_A"]
    a, b = bounds[0]-pad, bounds[1]+pad
    if not all(map(isfinite, [a,b,low,high])) or low > high:
        raise ValueError("invalid current interval")
    if b < low or a > high:
        return "outside"
    return "inside" if low <= a and b <= high else "overlap"


def screen(*, model, candidates, observations, setups, requirements, sigma_margin=0.):
    """Apply shared processes to continuous exposures, retaining blind failures."""
    from .film_tensor import current_range
    def predict(process, setup):
        spec = setups[setup]
        regions = spec["regions"] if isinstance(spec, dict) else [spec]
        if not regions:
            raise ValueError("empty region union")
        parts = []
        for states in regions:
            fields = {"layers","incident","wavelength_nm","angle_deg"}
            if any(set(s) != fields for s in states):
                raise ValueError("expected air ports and four state fields")
            parts.append(current_range(model, states, process=process))
        if len(parts) == 1:
            return parts[0]
        else:
            spans = [p["current_range_A"] for p in parts]
            hull = ([min(x[0] for x in spans), max(x[1] for x in spans)]
                    if all(spans) else None)
            return dict(
                regions=parts, current_range_A=hull,
                status="covered" if hull else "incomplete",
                calibration_sigma_upper_A=max(
                    p["calibration_sigma_upper_A"] for p in parts) if hull else None)

    return _screen(candidates, observations, setups, requirements, sigma_margin,
                   model["observations"], model["source"], predict)


def _screen(candidates, observations, setups, requirements, sigma_margin,
            calibration, source, predict):
    if not candidates or not requirements or not isfinite(sigma_margin) or sigma_margin < 0:
        raise ValueError("need candidates, requirements and nonnegative sigma multiplier")
    used = {row["id"].strip() for row in calibration}
    checks = {}
    for row in observations:
        name = row["id"].strip()
        if (not name or name in used or row["split"] not in ("witness","product")
                or not row["source"].strip() or row["kind"] not in ("measured","synthetic")):
            raise ValueError("require distinct, labeled observations separate from calibration")
        used.add(name)
        value, tol = row["current_A"], row["tolerance_A"]
        if not isfinite(tol) or tol < 0 or (value is not None and not isfinite(value)):
            raise ValueError("invalid observation")
        limits = (None,None) if value is None else (value-tol,value+tol)
        checks[name] = (row["split"], row["setup"], limits)
    for key, limits in requirements.items():
        low, high = limits
        if key not in setups or not all(map(isfinite, limits)) or low > high:
            raise ValueError("invalid setup or current limits")
    reports = {}
    for key, process in candidates.items():
        predictions = {}
        def evaluate(setup, limits):
            if setup not in predictions:
                predictions[setup] = predict(process, setup)
            return _compare(predictions[setup], *limits, sigma_margin)

        tests = {name: evaluate(setup, limits) for name, (split,setup,limits) in checks.items()
                 if split == "witness"}
        outcomes = set(tests.values())
        witness = ("excluded" if "outside" in outcomes else
                   "retained" if outcomes == {"inside"} else "possible")
        blind, system = {}, {}
        if witness != "excluded":
            blind = {name: evaluate(setup, limits) for name,(split,setup,limits) in checks.items()
                     if split == "product"}
            system = {s: evaluate(s, limits) for s,limits in requirements.items()}
        reports[key] = dict(witness=witness, tests=tests, product=blind,
                            system=system, predictions=predictions)
    pool = [r for r in reports.values() if r["witness"] != "excluded"]
    bands = {}
    for setup in requirements:
        spans = [r["predictions"][setup]["current_range_A"] for r in pool]
        bands[setup] = ([min(s[0] for s in spans), max(s[1] for s in spans)]
                        if spans and all(spans) else None)
    def unanimous(field, result):
        return all(set(r[field].values()) == {result} for r in pool)
    verdict = ("inconsistent" if not pool else
               "unresolved" if not any(r["witness"] == "retained" for r in pool) else
               "validation_failed" if any("outside" in r["product"].values() for r in pool) else
               "unvalidated" if not unanimous("product", "inside") else
               "pass" if unanimous("system", "inside") else
               "fail" if all("outside" in r["system"].values() for r in pool) else "unresolved")
    return dict(status=verdict, reports=reports, current_hulls_A=bands,
                calibration_source=source, observations=observations,
                requirements=requirements, sigma_margin=sigma_margin)
