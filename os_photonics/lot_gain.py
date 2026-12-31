"""Sweep one unknown positive responsivity correction over a finite coating lot."""
from collections import defaultdict
from fractions import Fraction
from math import isfinite


def _intersect(a, b):
    if a is None or b is None:
        return None
    low, high = max(a[0], b[0]), min(a[1], b[1])
    opened = any(i[1] == high and i[2] for i in (a, b))
    if low < high or (low == high and not opened):
        return low, high, opened
    return None


def _union(spans):
    out = []
    for span in sorted(s for s in spans if s is not None):
        if not out or out[-1][1] < span[0]:
            out.append(span)
        else:
            lo, hi, opened = out[-1]
            if hi < span[1] or (hi == span[1] and opened):
                out[-1] = lo, span[1], span[2]
    return out


def _candidate(domain, check, product, settings, robust):
    # Re-evaluate detector constraints, retaining all non-current grades.
    grades = [v for k, v in check["grades"].items() if k != "receiver"]
    grades.extend(b.get("power_status", b["status"]) for b in product["bands"])
    if "fail" in grades or (robust and set(grades) - {"pass", "ungraded"}):
        return None
    low, high, opened = domain
    for b in product["bands"]:
        if "detector" not in b:
            continue
        meter, config = b["detector"], settings[b["id"]]
        dark = Fraction(meter.get("dark_A", 0))
        sat = meter.get("saturation_A")
        floor = Fraction(config.get("min_A", 0))
        ceilings = []
        if sat is not None:
            ceilings.append((Fraction(sat) - dark, True))
        if "max_A" in config:
            ceilings.append((Fraction(config["max_A"]), False))
        if "holdout" in meter:
            h = meter["holdout"]
            if h.get("saturated"):
                return None
            signal, tol = Fraction(h["raw_A"]) - dark, Fraction(h["tolerance_A"])
            floor = max(floor, signal - tol)
            ceilings.append((signal + tol, False))
        # g*[a,b] must be contained in the allowed interval for a guarantee,
        # or intersect it for possible agreement. None is unbounded above.
        a, bmax = meter["current_A"]
        test_low, test_high = (a, bmax) if robust else (bmax, a)
        if floor > 0 and test_low is not None:
            if test_low == 0:
                return None
            low = max(low, floor / Fraction(test_low))
        for ceiling, strict in ceilings:
            if ceiling < floor or (strict and ceiling == floor) or test_high is None:
                return None
            if test_high > 0:
                edge = ceiling / Fraction(test_high)
                if edge < high or (strict and edge == high):
                    high, opened = edge, strict
    return _intersect(domain, (low, high, opened))


def _windows(unit, domain, settings):
    report = unit.get("report")
    if not report or not report["checks"] or unit["reason"] == "repeated_unit_spectrum":
        return None, [domain]
    guaranteed = None if unit.get("missing_holdouts") else domain
    possible = []
    for check, product in zip(report["checks"], report["batch"]["result"]["products"]):
        guaranteed = _intersect(guaranteed, _candidate(domain, check, product, settings, True))
        possible.append(_candidate(domain, check, product, settings, False))
    return guaranteed, _union(possible)


def _describe(span):
    if span is None:
        return None
    return dict(interval=[float(x) for x in span[:2]], upper_open=span[2],
                ratios=[str(x) for x in span[:2]])


def _extrema(domain, spans):
    # Closed starts, open ends, then closed ends. Count isolated points too.
    events = defaultdict(lambda: [0, 0])
    events[domain[0]]
    events[domain[1]]
    for lo, hi, opened in spans:
        events[lo][0] += 1
        events[hi][0 if opened else 1] -= 1
    low, high, count = len(spans), 0, 0
    for x, (at, after) in sorted(events.items()):
        count += at
        low, high = min(low, count), max(high, count)
        count += after
        if x < domain[1]:
            low = min(low, count)
    return low, high


def assess(nominal, protocol, shared_gain):
    """Bound the count without independently choosing a different gain per unit."""
    if not isinstance(shared_gain, dict) or set(shared_gain) != {"source", "interval"}:
        raise ValueError("identify the source and interval for the shared calibration")
    source, bounds = shared_gain["source"], shared_gain["interval"]
    if (not isinstance(source, str) or not source.strip() or not isinstance(bounds, list)
            or len(bounds) != 2 or not all(type(x) in (int, float) and isfinite(x) for x in bounds)
            or not 0 < bounds[0] <= bounds[1]):
        raise ValueError("expected a named, positive closed gain interval")
    settings = {b["id"]: b.get("detector", {}) for b in protocol["receiver"]["bands"]
                if "detector" in b or b["id"] in protocol.get("detector_files", {})}
    if not settings:
        raise ValueError("shared_gain requires a detector")
    domain = Fraction(bounds[0]), Fraction(bounds[1]), False
    units, definite, outer = [], [], []
    for unit in nominal["units"]:
        guaranteed, possible = _windows(unit, domain, settings)
        if guaranteed:
            definite.append(guaranteed)
        outer.extend(possible)
        status = "pass" if guaranteed == domain else "fail" if not possible else "unresolved"
        units.append(dict(id=unit["id"], status=status, guaranteed=_describe(guaranteed),
                          possible=[_describe(span) for span in possible]))
    low, high = _extrema(domain, definite)[0], _extrema(domain, outer)[1]
    minimum = nominal["min_pass"]
    status = "pass" if low >= minimum else "fail" if high < minimum else "unresolved"
    return dict(source=nominal["source"], kind=nominal["kind"], shared_gain=shared_gain,
                status=status, min_pass=minimum, pass_count=[low, high], units=units,
                nominal=nominal)
