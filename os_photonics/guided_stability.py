"""Offline one-period stability report for a prescribed film model."""
import argparse
import json
import sys

from .film_loads import _finite
from .guided_cycle import example as cycle_example
from .guided_growth import growth
from .guided_period_bound import period_bound


def example():
    """The synthetic held 120 mW case with a single block."""
    data = cycle_example()
    thermal = {k: v for k, v in data["thermal"].items() if k != "count"}
    return dict(source="Synthetic 120 mW normal vacuum incidence, full-face heating",
                pump=data["pump"], thermal=thermal, bath_K=data["bath_K"],
                incident_W=.12, peak_W=.048, frequency_Hz=.3*1000**.5/4e-4,
                multiplier=1., film_degree=8, support_degree=24, degree=20,
                order=16, phases=64, steps=200, tolerance_K=1e-10,
                segments=128, blocks=1, margin_per_s=40000.,
                decision_margin=.0001, relative_bracket=.01)


def assess(*, source, decision_margin, relative_bracket, **settings):
    """Report growth or contraction conditional on the time-discretization bound."""
    import numpy as np
    if (not isinstance(source, str) or not source.strip()
            or not all(_finite(v) and 0 < v < 1 for v in (decision_margin, relative_bracket))):
        raise ValueError("specify source and two fractional margins")
    output = dict(source=source, input=dict(settings, decision_margin=decision_margin,
                                           relative_bracket=relative_bracket),
                  model="normal incidence from vacuum, uniform face, fixed Galerkin trial spaces",
                  scope="linear perturbations of truncated periodic orbit, excludes rounding and model error",
                  artificial_derivative=settings.get("multiplier", 1.) != 1.)
    row = period_bound(**settings)
    if row["status"] != "computed":
        return dict(output, status=row["status"], stage=row.get("stage", "map"))
    matrix = row["monodromy"]
    roots = np.linalg.eigvals(matrix)
    candidate = max((float(v.real) for v in roots if v.imag == 0 and v.real > 0), default=None)
    bracket = None
    if candidate is not None:
        bracket = ((1-relative_bracket)*candidate, (1+relative_bracket)*candidate)
    result = growth(matrix, row["error"], margin=decision_margin, bracket=bracket)
    output.update(result, gain_midpoint=float(row["gain"]), gain_lower=float(row["lower"]),
                  map_error=row["error"], midpoint_positive_candidate=candidate,
                  real_rate_interval_per_s=None)
    if result.get("sign_change"):
        output["real_rate_interval_per_s"] = (np.log(bracket)*settings["frequency_Hz"]).tolist()
        if bracket[0] > 1+decision_margin:
            output["status"] = "growth"
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="print a complete synthetic request")
    args = parser.parse_args()
    try:
        result = example() if args.example else assess(**json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
    except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
