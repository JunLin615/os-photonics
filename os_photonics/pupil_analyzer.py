"""Propagate a stationary target-side analyzer fit to split-reference leakage."""
import json
import sys
from fractions import Fraction

from .analyzer_state import _axis, _interval, _prediction, _solver, compare
from .pupil_budget import _span
from .pupil_counts import solve as leakage


def project(*, source, full_T, full_C, dark_T, dark_C, readings, tangents=4):
    """Outer Q,U strips from fit rows only, with the held-channel audit separate."""
    if type(tangents) is not int or tangents < 1:
        raise ValueError("positive number of directions per quadrant required")
    audit = compare(source=source, full_T=full_T, full_C=full_C, dark_T=dark_T,
                    dark_C=dark_C, readings=readings)
    report = dict(audit=audit, tangents=tangents)
    if "fit_witness" not in audit:
        return report
    fit = [(_axis(row["analyzer_quv"]), _interval(row["T"]), _interval(row["C"]))
           for row in readings if row["split"] == "fit"]
    solve = _solver(fit, (_interval(full_T), _interval(dark_T)),
                    (_interval(full_C), _interval(dark_C)))
    witness = solve()
    # Integer directions avoid any axis rounding in the emitted inequalities.
    # Scale to L1 norm <= 1 to use the unit-disk bisection in _prediction.
    directions = {}
    for i in range(tangents):
        x, y = (tangents*tangents-i*i, 2*i*tangents) if i else (1, 0)
        directions[x, y] = directions[-y, x] = None
    for row in readings:
        if row["split"] == "fit":
            x, y, _ = row["analyzer_quv"]
            if x or y:
                directions[x, y] = None
    strips = []
    for a, b in directions:
        x, y = Fraction(str(a)), Fraction(str(b))
        norm = abs(x)+abs(y)
        axis = x/norm, y/norm, Fraction(0)
        shares = _prediction(solve, axis, witness)["share"]
        # These bisection endpoints are dyadic with <= 32 fractional bits.
        strips.append([a, b, *_span([(2*Fraction(t)-1)*norm for t in shares])])
    return dict(report, projections=strips, Q=strips[0][2:], U=strips[1][2:])


def solve(*, design, observation, assessment, analyzer, common_lab_state, budget=None,
          tangents=4):
    """Compare correlated and independent Q,U uncertainty on the same pilot frames."""
    if common_lab_state is not True:
        return dict(status="unresolved", reason="no common target Stokes calibration")
    if {"Q", "U", "degree_max", "projections", "tangents"} & assessment.keys():
        raise ValueError("source constraints must come from the target analyzer fit")
    if any("polarization" in row for row in design["target"]):
        raise ValueError("expected a common target source")
    state = project(**analyzer, tangents=tangents)
    report = dict(analyzer=state, status=state["audit"]["status"])
    if "projections" not in state:
        return report
    args = dict(design=design, observation=observation, budget=budget)
    box = dict(assessment, Q=state["Q"], U=state["U"], tangents=tangents)
    report["box"] = leakage(**args, assessment=box)
    report["joint"] = leakage(**args, assessment=dict(box, projections=state["projections"]))
    if report["status"] == "not_excluded":
        report["status"] = report["joint"]["status"]
    return report


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
