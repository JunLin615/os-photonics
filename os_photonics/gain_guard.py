"""Add independent simultaneous gain standards to a timed moment measurement."""
from fractions import Fraction as F
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_moment_counts import solve as moments
from .sector_pupil import _interval, _number


def solve(*, measurement, standards, simultaneous_gain, independent_standards):
    """Standards use calibrated balanced shares. Reserve half the family risk for them."""
    if simultaneous_gain is not True or independent_standards is not True:
        return dict(status="unresolved", reason="unconfirmed reference conditions")
    flags = ("independent_response", "balanced_kernel", "stationary", "stable_dark",
             "simultaneous", "independent_poisson", "unsaturated")
    if not all(measurement.get(key) is True for key in flags):
        return dict(status="unresolved", reason="unconfirmed measurement assumptions")
    frames = measurement["frames"]
    if (not standards or not measurement.get("outward") or measurement.get("conditional")
            or not measurement.get("times_s")):
        raise ValueError("need timed outward measurement and simultaneous standards")
    risk = _number(measurement["risk"])
    if not F("2e-12") <= risk < 1:
        raise ValueError("unsupported simultaneous risk")
    by_id = {row["id"]: dict(row) for row in frames}
    ids = set(by_id) | {row["dark"]["id"] for row in frames}
    if len(ids) != 2*len(frames):
        raise ValueError("nonunique exposure identifiers")
    alpha = risk/(2*len(standards))
    checked = {}
    for pilot in standards:
        key = pilot["frame_id"]
        if key not in by_id or key in checked:
            raise ValueError("one standard per selected bright frame")
        for name in (pilot["id"], pilot["dark"]["id"]):
            if not isinstance(name, str) or not name.strip() or name in ids:
                raise ValueError("expected unique exposure identifiers")
            ids.add(name)
        a, b = _interval(pilot["plus_share"])
        if not 0 < a <= b < 1:
            raise ValueError("standard shares must be strictly interior")
        dark = _Dark(pilot["dark"], 1, float(alpha), raw_risk=alpha/4)
        net = dark.add(pilot)
        if net is None:
            return dict(status="count_mismatch", frame_id=key)
        p, q = dark.probability(net)
        lo, hi = _interval(by_id[key]["gain"])
        if p == 1 or q == 0:
            return dict(status="gain_mismatch", frame_id=key)
        lo = max(lo, p*(1-b)/((1-p)*b))
        if q < 1:
            hi = min(hi, q*(1-a)/((1-q)*a))
        if lo > hi:
            return dict(status="gain_mismatch", frame_id=key)
        by_id[key]["gain"] = _span([lo, hi])
        checked[key] = dict(id=pilot["id"], gain=by_id[key]["gain"], counts=dark.describe())
    # Use a downward-rounded family allocation for the main frames.
    main = _span([risk/2])[0]
    result = moments(**dict(measurement, frames=list(by_id.values()), risk=main))
    return dict(result, science_risk=main, risk=measurement["risk"], standards=checked)
