"""Add independent simultaneous gain standards to a timed moment measurement."""
from fractions import Fraction as F
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_moment_counts import solve as moments
from .sector_pupil import _interval, _number


def solve(*, measurement, standards, simultaneous_gain, independent_standards):
    """Standards use calibrated balanced shares. Reserve half the family risk for them."""
    return _solve(measurement, standards, simultaneous_gain, independent_standards, None)


def timed(*, measurement, standards, reference_times_s, shared_drift, independent_standards):
    """Use effective times keyed by standard ID and one Lipschitz gain history."""
    if (not isinstance(reference_times_s, dict)
            or set(reference_times_s) != {p["id"] for p in standards}):
        raise ValueError("supply a time for every standard ID")
    return _solve(measurement, standards, shared_drift, independent_standards, reference_times_s)


def _solve(measurement, standards, confirmed, independent_standards, times):
    if confirmed is not True or independent_standards is not True:
        return dict(status="unresolved", reason="unconfirmed reference conditions")
    flags = ("independent_response", "balanced_kernel", "stationary", "stable_dark",
             "simultaneous", "independent_poisson", "unsaturated")
    if not all(measurement.get(key) is True for key in flags):
        return dict(status="unresolved", reason="unconfirmed measurement assumptions")
    frames = measurement["frames"]
    if (not standards or not measurement.get("outward") or measurement.get("conditional")
            or not measurement.get("times_s")):
        raise ValueError("need timed outward measurement and standards")
    risk = _number(measurement["risk"])
    if not F("2e-12") <= risk < 1:
        raise ValueError("unsupported simultaneous risk")
    by_id = {row["id"]: dict(row) for row in frames}
    ids = set(by_id) | {row["dark"]["id"] for row in frames}
    if len(ids) != 2*len(frames):
        raise ValueError("nonunique exposure identifiers")
    alpha = risk/(2*len(standards))
    checked = {}
    pilots = []
    if times is not None:
        rate = _number(measurement["gain_rate_per_s"])
        if rate < 0:
            raise ValueError("negative drift limit")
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
        lower = p*(1-b)/((1-p)*b*right)
        if times is not None:
            time = _number(times[pilot["id"]])
            upper = q*(1-a)/((1-q)*a*left) if q < 1 else None
            pilots.append((key, time, lower, upper))
            checked[key] = dict(id=pilot["id"], counts=dark.describe(),
                                time_s=times[pilot["id"]], gain_factor=pilot.get("gain_factor", [1, 1]))
            continue
        lo = max(lo, lower)
        if q < 1:
            hi = min(hi, q*(1-a)/((1-q)*a*left))
        if lo > hi:
            return dict(status="gain_mismatch", frame_id=key)
        by_id[key]["gain"] = _span([lo, hi])
        checked[key] = dict(id=pilot["id"], gain=by_id[key]["gain"], counts=dark.describe())
        if "gain_factor" in pilot:
            checked[key]["gain_factor"] = pilot["gain_factor"]
    if pilots:
        # Check reference-reference distances too. A close pair may disagree
        # even when both allow the same gain at every science time.
        for key, t, _, hi in pilots:
            if hi is not None and any(a > hi+rate*abs(t-u) for _, u, a, _ in pilots):
                return dict(status="gain_mismatch", frame_id=key)
        for key, frame in by_id.items():
            t = _number(measurement["times_s"][key])
            lo, hi = _interval(frame["gain"])
            if lo <= 0:
                raise ValueError("expected positive science gains")
            for _, u, a, b in pilots:
                distance = rate*abs(t-u)
                lo = max(lo, a-distance)
                if b is not None:
                    hi = min(hi, b+distance)
            if lo > hi:
                return dict(status="gain_mismatch", frame_id=key)
            frame["gain"] = _span([lo, hi])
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
