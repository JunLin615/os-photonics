"""Fixed-family split-reference counts through to a pupil leakage decision."""
import json
import math
import sys

from .count_limits import solve as count_limits
from .pupil_budget import compare
from .pupil_stokes import SharedMonitor
from .pupil_weighted import Monitor


def _ratio(row, ceiling):
    # Recover g times the optical fraction before clipping at unity.
    if "signal_probability" in row:
        a, b = row["signal_probability"]
        lo = a/(1-a) if a < 1 else math.inf
        hi = b/(1-b) if b < 1 else ceiling
    else:
        a, b = row["signal"]["net"]
        c, d = row["reference"]["net"]
        lo = a/d if d else 0.
        hi = b/c if c else ceiling
    return max(0., math.nextafter(lo, 0.)), min(ceiling, math.nextafter(hi, math.inf))


def prepare(*, source, kind, frames, unit_ratio, alpha, linear_poisson, simultaneous,
            unsaturated, shared_ratio, panels=1):
    """Make a joint collection of monitor readings from a fixed count family."""
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer gain panel count required")
    if simultaneous is not True or unsaturated is not True or shared_ratio is not True:
        return dict(status="unresolved", reason="timing, saturation or unshared reference response",
                    source=source, kind=kind)
    raw, keys = [], []
    for frame in frames:
        row = dict(frame)
        key = row.pop("pattern")
        if key not in ("clear", "positive", "negative") or "reference_count" not in row:
            raise ValueError("use a paired clear or active monitor frame")
        if "unit_ratio" in row or "constant_mark_stream" in row:
            raise ValueError("one common unit ratio and fixed acquisitions required")
        keys.append(key)
        raw.append(dict(row, unit_ratio=unit_ratio))
    if not set(keys)-{"clear"}:
        raise ValueError("expected an active pattern")
    counts = count_limits(source=source, kind=kind, frames=raw, alpha=alpha, linear_poisson=linear_poisson)
    report = dict(counts=counts, patterns=keys, unit_ratio=unit_ratio)
    if counts["status"] != "bounded":
        return dict(report, status="incompatible", reason="individual count intervals")
    g, h = unit_ratio
    products = {}
    for key, row in zip(keys, counts["rows"]):
        lo, hi = _ratio(row, h)
        a, b = products.get(key, (0., h))
        products[key] = max(a, lo), min(b, hi)
    report["products"] = products
    # Clear has F=1. All other products must satisfy 0 <= g F <= g.
    # The same g must work for every frame and repeated pattern.
    lower = max(g, max(a for a, _ in products.values()))
    upper = products.get("clear", (g, h))[1]
    if lower > upper or any(a > b for a, b in products.values()):
        return dict(report, status="incompatible", reason="shared response or repeated pattern")
    edges = [lower]+[lower+(upper-lower)*(i/panels) for i in range(1, panels)]+[upper]
    family = []
    for start, end in zip(edges, edges[1:]):
        family.append({k: dict(reading=[a, b], gain=[start, end], offset=[0, 0])
                       for k, (a, b) in products.items() if k != "clear"})
    return dict(report, status="prepared", calibrated_ratio=[lower, upper], reading_family=family)


def solve(*, design, assessment, observation, budget=None):
    """Keep the same count family across all optical and calibration hypotheses."""
    if "readings" in assessment:
        raise ValueError("supply raw observations instead of preprocessed readings")
    prepared = prepare(**observation)
    if prepared["status"] != "prepared":
        return prepared
    family = prepared["reading_family"]
    if budget is not None:
        result = compare(design=design, assessment=assessment, reading_family=family, **budget)
        return dict(observation=prepared, budget=result,
                    status=result.get("status") or result["shared_all"]["status"])
    cls = Monitor if any("polarization" in t for t in design["target"]) else SharedMonitor
    monitor = cls(**design)
    rows = [monitor.assess(**assessment, readings=row) for row in family]
    report = dict(observation=prepared, recipe=monitor.recipe(), alternatives=rows)
    rows = [row for row in rows if row["status"] != "incompatible"]
    if not rows:
        return dict(report, status="incompatible")
    lo = min(row["residual_W"][0] for row in rows)
    hi = max(row["residual_W"][1] for row in rows)
    status = "below" if hi < 0 else "above" if lo > 0 else "unresolved"
    return dict(report, status=status, residual_W=[lo, hi])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
