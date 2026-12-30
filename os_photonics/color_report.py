"""Paired signal contrast with one unknown common reference-to-sample scale ratio."""
from fractions import Fraction as F
from .count_decimal import interval
from .paired_scale import common
from .scale_dual import system, propose, certify


def solve(*, source, kind, colors, risk, power_W, reference_scale, independent=False,
          stationary=False, linear_poisson=False, unsaturated=False, shared_ratio=False,
          matched_samples=False, shared_gain=False, panels=32, dual=False, scale_gap=None):
    """Each color has two equally weighted samples, one reference and one gain."""
    if not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured"):
        raise ValueError("provide a source and kind")
    alpha, power = F(str(risk)), F(str(power_W))
    if (len(colors) != 2 or not F("1e-12") <= alpha < 1 or power <= 0
            or type(panels) is not int or not 1 <= panels <= 1024 or type(dual) is not bool):
        raise ValueError("invalid pair, risk, per-color power or method")
    report = dict(source=source, kind=kind, risk=str(alpha), power_W=str(power),
                  status="unresolved", difference_W=None)
    gap = F(0)
    if scale_gap is not None:
        gap = F(str(scale_gap))
        if gap < 0 or shared_ratio is not False:
            raise ValueError("choose shared_ratio or a nonnegative calibrated scale gap")
        report["scale_gap"] = str(gap)
    if not all(v is True for v in (independent, stationary, linear_poisson, unsaturated,
                                    shared_ratio if scale_gap is None else True, matched_samples, shared_gain)):
        return dict(report, reason="required exposure or calibration assumptions unavailable")
    ids = set()
    shifts = 0

    def box(frame):
        nonlocal shifts
        dark = frame["dark"]
        ratio = F(str(dark["duration_ratio"]))
        if ratio <= 0:
            raise ValueError("expected positive blocked exposure duration ratio")
        for row in (frame, dark):
            name = row["id"]
            if not isinstance(name, str) or not name.strip() or name in ids or len(row["ports"]) != 2:
                raise ValueError("need two counts and a unique ID per exposure")
            ids.add(name)
        result = []
        for on, off in zip(frame["ports"], dark["ports"]):
            light, bg = [interval(n, risk=alpha/24) for n in (on, off)]
            shifts += sum(v > 0 for r in (light, bg) for v in r["ulps"])
            a, b = light["bounds"]
            c, d = bg["bounds"]
            result.append((max(F(0), a-d/ratio), b-c/ratio))
        return result

    def limits(pair):
        a, b = [F(str(x)) for x in pair]
        return a, b

    groups = []
    for color in colors:
        if len(color["samples"]) != 2:
            raise ValueError("need two samples per color")
        groups.append(dict(samples=[box(row) for row in color["samples"]],
                           reference=box(color["reference"]), gain=limits(color["gain"]),
                           reference_share=limits(color["reference_share"])))
    report.update(expanded=shifts, panels=panels)
    if any(a > b for g in groups for pair in [g["reference"], *g["samples"]] for a, b in pair):
        return dict(report, status="count_mismatch")
    if any(a == 0 for g in groups for a, b in g["reference"]):
        return dict(report, reason="nonpositive lower reference signal")
    scale = limits(reference_scale)
    bounds = common(colors=groups, reference_scale=scale, panels=panels, scale_gap=gap)
    if bounds is None:
        return dict(report, status="calibration_mismatch")
    lo, hi = bounds
    if dual:
        norm = max(v for g in groups for _, v in g["reference"])
        model = system(colors=groups, reference_scale=scale, normalizer=norm, scale_gap=gap)
        try:
            left, right = [certify(model, propose(model, s), s) for s in (1, -1)]
        except ModuleNotFoundError as exc:
            if exc.name not in ("numpy", "scipy"):
                raise
            report["dual"] = "missing_dependency"
        else:
            lo, hi = max(lo, left), min(hi, right)
            report["dual"] = "intersected"
    if lo > hi:
        return dict(report, status="calibration_mismatch")
    # Each color's incident power multiplies its mean signed share.
    values = [2*power*(v-1) for v in (lo, hi)]
    return dict(report, status="outer", difference_W=list(map(str, values)),
                sign="positive" if lo > 1 else "negative" if hi < 1 else "unresolved")


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
