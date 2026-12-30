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
        # Pilot ratio gain is the concurrent science gain times a
        # separately bounded transfer factor. It may vary across rows.
        left, right = _interval(pilot.get("gain_factor", [1, 1]))
        if left <= 0:
            raise ValueError("standard transfer factors must be positive")
        lo = max(lo, p*(1-b)/((1-p)*b*right))
        if q < 1:
            hi = min(hi, q*(1-a)/((1-q)*a*left))
        if lo > hi:
            return dict(status="gain_mismatch", frame_id=key)
        by_id[key]["gain"] = _span([lo, hi])
        checked[key] = dict(id=pilot["id"], gain=by_id[key]["gain"], counts=dark.describe())
        if "gain_factor" in pilot:
            checked[key]["gain_factor"] = pilot["gain_factor"]
    # Use a downward-rounded family allocation for the main frames.
    main = _span([risk/2])[0]
    result = moments(**dict(measurement, frames=list(by_id.values()), risk=main))
    return dict(result, science_risk=main, risk=measurement["risk"], standards=checked)


def select(*, model, frames, count):
    """Preselect bright frame IDs by absolute calibrated response weight only."""
    weights = [abs(F(str(x))) for x in model["multipliers_W"]]
    if (type(count) is not int or not 0 < count <= len(frames)
            or len(weights) != len(frames) or len(weights) % 2):
        raise ValueError("invalid count or coefficient length")
    ids = []
    for i, row in enumerate(frames):
        if ((row["state"], row["order"]) != divmod(i, len(frames)//2)
                or not isinstance(row["id"], str) or not row["id"].strip() or row["id"] in ids):
            raise ValueError("expected distinct IDs ordered by state and moment")
        ids.append(row["id"])
    return [ids[i] for i in sorted(range(len(ids)), key=lambda i: (-weights[i], i))[:count]]
