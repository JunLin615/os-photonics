"""Compare grouped pump forecasts and signed probe paths under one family risk."""
from fractions import Fraction as Q
import json
import sys

from .film_loads import _finite
from .patch_fringe import _interval
from .patch_influence import _upper
from .patch_monitor_counts import solve as predict
from .patch_phase import _merge, solve as invert


def _compare(prediction, probe, tolerance):
    if prediction["status"] != "computed" or probe["status"] != "bounded":
        return dict(status="unresolved", tolerance="unresolved")
    low, high = map(Q, prediction["prediction"]["outer"])
    regions = [tuple(map(Q, pair)) for pair in probe["regions_m"]]
    delta = _merge((a-high, b-low) for a, b in regions)
    overlap = _merge((max(a, low), min(b, high)) for a, b in regions)
    least = min(max(a, -b, Q(0)) for a, b in delta)
    worst = max(max(abs(a), abs(b)) for a, b in delta)
    decision = "within" if worst <= tolerance else "outside" if least > tolerance else "unresolved"
    return dict(status="overlap" if overlap else "separated", tolerance=decision,
                common_m=[_interval(*pair) for pair in overlap],
                probe_minus_prediction_m=[_interval(*pair) for pair in delta],
                absolute_m=_interval(least, worst))


def solve(*, pump, probes, alpha, tolerance_m, readout, registered, references=None, drift=None):
    """Compare each independent probe reconstruction against the same prediction.

    readout identifies the ordered differential paths and phase baseline.
    registered declares a common definition and nominal loading. Inputs
    must omit individual alpha values. The probe prior must be specified
    without using the monitor data or prediction.
    """
    if (not _finite(alpha) or not 0 < alpha < 1 or not _finite(tolerance_m) or tolerance_m < 0
            or not isinstance(readout, str) or not readout.strip()
            or pump["sensitivity"]["unit"] != "m" or not isinstance(probes, dict)
            or not probes or not all(isinstance(k, str) and k.strip() for k in probes)
            or "alpha" in pump["monitor"] or any("alpha" in row for row in probes.values())):
        raise ValueError("supply a named OPD comparison, one risk and named probe groups")
    if references is None:
        references = {}
    if (not isinstance(references, dict) or set(references).intersection(probes)
            or any(not isinstance(k, str) or not k.strip() or "alpha" in v for k, v in references.items())):
        raise ValueError("provide separately named reference groups without alpha")
    groups = {**probes, **references}
    each = -_upper(-Q(alpha)/(2*len(groups)))
    if each < 1e-12:
        raise ValueError("risk too small for the individual count inversions")
    report = dict(readout=readout, alpha=alpha, tolerance_m=tolerance_m,
                  monitor_alpha=alpha/2, each_probe_alpha=each)
    if registered is not True:
        return dict(report, status="unresolved", reason="unregistered probe comparison")

    # Reconstruct before predicting. No predicted sign, range or alias
    # enters the inverse, even for a repeated exposure.
    reconstructed = {key: invert(**row, alpha=each) for key, row in groups.items()}
    prediction = predict(**dict(pump, monitor=dict(pump["monitor"], alpha=alpha/2)))
    selected = reconstructed
    if drift is not None:
        from .patch_drift import _condition
        report["drift"] = _condition(groups, reconstructed, **drift)
        if report["drift"]["status"] != "conditioned":
            return dict(report, status=report["drift"]["status"], pump=prediction,
                        probes=reconstructed, comparisons=None)
        selected = report["drift"]["groups"]
    checks = {key: _compare(prediction, selected[key], Q(tolerance_m)) for key in probes}
    status = "unresolved" if any(v["status"] == "unresolved" for v in checks.values()) else "compared"
    return dict(report, status=status, pump=prediction, probes=reconstructed, comparisons=checks)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
