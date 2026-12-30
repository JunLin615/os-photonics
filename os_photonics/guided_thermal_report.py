"""Offline continuous-film temperature and free thermal recovery checks."""
import argparse
import json
import sys

from .guided_cycle import example as cycle_example
from .guided_depth_trap import depth_trap
from .guided_phase_weight import weighted_trap
from .guided_recovery import recovery, weighted_recovery
from .guided_disturbance import disturbance
from .guided_drive_region import region


_METHODS = ("steady", "weighted", "region", "recovery", "shifted", "disturbance")


def example(method="recovery"):
    """Synthetic requests for a fixed bath and uniform normal vacuum illumination."""
    data = cycle_example()
    common = dict(source="Synthetic 600 mW pump, normal vacuum incidence",
                  method=method, bath_K=300., incident_W=.6,
                  pump=data["pump"], thermal={k: v for k, v in data["thermal"].items() if k != "count"},
                  segments=64, rounds=24, guard_K=1e-5, expansion_K=.01)
    if method == "steady":
        return dict(common, peak_W=0., frequency_Hz=0.)
    common.update(cells=512, phases=256, samples=64, order=12, frequency_Hz=data["frequency_Hz"])
    if method == "weighted":
        return dict(common, peak_W=.36, iterations=60)
    if method == "region":
        return dict(common, peak_W=.12, iterations=60, drive_errors_W=[.001]*3, partitions=[1, 1])
    if method == "recovery":
        return dict(common, peak_W=.12, initial_K=.001, rates_per_s=[100, 1000, 5000, 10000])
    if method in ("shifted", "disturbance"):
        common.update(peak_W=.12, initial_K=.001, rates_per_s=[1000., 5000.], iterations=60, weight_steps=6)
        if method == "disturbance":
            common["errors"] = [[.001, None], [.005, 1e-8]]
        return common
    raise ValueError("unknown thermal method")


def assess(*, source, method, **settings):
    """Separate physical temperature estimates, exclusions and unavailable checks."""
    if not isinstance(source, str) or not source.strip() or method not in _METHODS:
        raise ValueError("specify a source and a supported method")
    if method == "steady" and (settings["peak_W"] != 0 or settings["frequency_Hz"] != 0):
        raise ValueError("steady requires zero modulation and frequency")
    report = dict(input=dict(settings, source=source, method=method),
                  model="one-dimensional instantaneous absorption, normal from vacuum, fixed bath",
                  scope="steady" if method == "steady" else "drive-periodic",
                  excludes="rounding, lateral variations, mechanical feedback and measurement uncertainty",
                  physical_front_peak_K=None, recovery=None)
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(report, status="missing_dependency", dependency="numpy")
    if method == "steady":
        row = depth_trap(**settings)
    elif method == "region":
        row = region(**settings)
    elif method == "weighted":
        row = weighted_trap(**settings, phase_residual=True)
    else:
        run = {"recovery": recovery, "shifted": weighted_recovery, "disturbance": disturbance}[method]
        result = run(**settings)
        row = result["orbit"]
        key = "disturbance" if method == "disturbance" else "recovery"
        report[key] = {k: v for k, v in result.items() if k != "orbit"}
    report["status"] = row["status"]
    if "depth" in row:
        row = row["depth"]
    if "history" in row:
        history = row["history"]
        report["depth_rounds"] = len(history)
        for key in ("gap_K", "margin_K"):
            if key in row:
                report[key] = float(row[key])
        if "image" in row:
            report["ratio"] = float(row["image"]["ratio"])
        if row["status"] == "unique_in_box":
            report["physical_front_peak_K"] = list(map(float, history[-1]["front_peak_K"]))
    else:
        report.update({k: v for k, v in row.items() if k != "front_peak_K"})
        if row["status"] == "unique_in_box":
            report["physical_front_peak_K"] = row["front_peak_K"]
        elif "front_peak_K" in row:
            report["projected_only_front_peak_K"] = row["front_peak_K"]
    report["numpy_version"] = np.__version__
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", choices=_METHODS)
    args = parser.parse_args()
    try:
        result = example(args.example) if args.example else assess(**json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
    except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
