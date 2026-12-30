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
from .guided_confinement import confinement
from .guided_plateau import plateau
from .guided_gate_floor import gate_floor


_METHODS = ("steady", "weighted", "region", "recovery", "shifted", "disturbance",
            "confinement", "plateau", "ramp_arb", "gate_floor")
_SYNTHETIC = "Synthetic 532 nm film, fixed decimal ramp comparison"


def example(method="recovery"):
    """Synthetic requests for a fixed bath and uniform normal vacuum illumination."""
    data = cycle_example()
    common = dict(source="Synthetic 600 mW pump, normal vacuum incidence",
                  method=method, bath_K=300., incident_W=.6,
                  pump=data["pump"], thermal={k: v for k, v in data["thermal"].items() if k != "count"},
                  segments=64, rounds=24, guard_K=1e-5, expansion_K=.01)
    if method == "ramp_arb":
        return dict(method=method, source=_SYNTHETIC, segments=64, ratio=".08", stop=2,
                    steps=24, bits=96, refine=True, multiple=True, preheat=True, coupled=True)
    if method == "gate_floor":
        data = example("plateau")
        del data["floor_W"]
        width = 6*data["step_s"]
        return dict(data, method=method, source="Synthetic four gates on a constant pump",
                    gain=[.995, 1.005], offset_W=[-.002, .002], slew_W_s=200.,
                    readings=[[(i+.5)*width, .8*width, .1*width, .8, .001] for i in range(4)])
    if method == "plateau":
        from .guided_recovery import _memory
        tau = _memory(common["thermal"])
        return dict(method=method, source="Synthetic sustained 800 mW floor, normal vacuum incidence",
                    pump=common["pump"], thermal=common["thermal"], segments=64, rounds=24,
                    bath_K=300., floor_W=.8, step_s=tau/4, guard_K=1e-5,
                    rates_per_s=[r/tau for r in (.25, .5, .75, .95)],
                    mode_rates_per_s=[r/tau for r in (.75, 1., 1.1, 1.2, 1.23, 1.25)])
    if method == "steady":
        return dict(common, peak_W=0., frequency_Hz=0.)
    common.update(cells=512, phases=256, samples=64, order=12, frequency_Hz=data["frequency_Hz"])
    if method == "confinement":
        return dict(common, source="Synthetic 600 mW pump plus 5 mW bias, normal vacuum incidence",
                    incident_W=.605, peak_W=.27, iterations=60, tail_K=1e-5,
                    rates_per_s=[1000., 5000., 10000.])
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


def _ramp(report, *, segments, ratio, stop, bits, **options):
    """Fixed synthetic data only. Do not label an Arb lower comparison as a temperature."""
    from decimal import Decimal, InvalidOperation
    if report["input"]["source"] != _SYNTHETIC or type(bits) is not int or bits < 32:
        raise ValueError("use the fixed synthetic source and at least 32 bits")
    if ratio is not None:
        try:
            if not isinstance(ratio, str) or not Decimal(ratio).is_finite() or Decimal(ratio) <= 0:
                raise ValueError("use a positive decimal ratio string or null for the 800 mW floor")
        except InvalidOperation as exc:
            raise ValueError("invalid frequency ratio") from exc
    report.update(scope="finite, synthetic decimal input only",
                  excludes="material uncertainty, measurement error and lateral or mechanical effects",
                  initial="film and support in [300, 320] K, fixed 300 K bath")
    try:
        import flint
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(report, status="missing_dependency", dependency="python-flint")
    from .guided_ramp_arb import check
    with flint.ctx.workprec(bits):
        result = check(segments, ratio, stop, **options)
    return dict(report, status=result["status"], comparison=result, flint_version=flint.__version__)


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
    if method == "ramp_arb":
        return _ramp(report, **settings)
    if method in ("confinement", "plateau", "gate_floor"):
        initial = ("film and support in pump.valid_K, arbitrary phase" if method == "confinement"
                   else "film in pump.valid_K, film and support at or above bath")
        report.update(scope="finite", initial=initial)
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(report, status="missing_dependency", dependency="numpy")
    if method in ("confinement", "plateau", "gate_floor"):
        run = {"confinement": confinement, "plateau": plateau, "gate_floor": gate_floor}[method]
        if method == "gate_floor":
            report.update(excludes="thermal rounding, lateral or mechanical effects, unmodeled calibration",
                          condition="assumes a compatible nonnegative power history")
        result = run(**settings)
        return dict(report, status=result["status"], comparison=result, numpy_version=np.__version__)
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
