"""A physical gate schedule with unknown whole-record correspondence."""
from fractions import Fraction as F
from math import nextafter
import json
import sys


def analyze(*, basis, frame, label_alpha, dark, independent_schedule,
            whole_records, independent_arms, bits=224, max_states=65536, pair_error_ppm=None, max_orders=40320):
    """Use known physical weights and doses, equal dark, fixed power ratio."""
    from flint import arb, ctx

    from .line_force import replay
    from .line_label_set import conditional_labels, edge_range, pair_orders
    from .line_readback import render_force
    from .radial_enclosure import _real

    gates = frame["phases"]
    n = len(gates)
    flags = ("synchronous", "unit", "matched_phase", "balanced", "poisson", "unsaturated", "equal_dark")
    if (not n or len(frame["weights"]) != n or any(F(x) <= 0 for x in frame["weights"])
            or any(v is not True for v in (independent_schedule, whole_records, independent_arms,
                                           frame["constant_power_ratio"], frame["matched_force_weights"]))
            or any(frame.get(k) is not None for k in ("boundary_ranges_s", "weight_ranges", "nominal_window_s"))
            or type(bits) is not int or not 96 <= bits <= 512 or F(dark) < 0
            or type(label_alpha) is not float or type(frame["alpha"]) is not float
            or not 0 < label_alpha < frame["alpha"] < 1):
        raise ValueError("require a known synchronous schedule and valid risk split")
    means, totals = [], []
    for p in gates:
        if (any(p.get(f) is not True for f in flags) or "backgrounds" in p or "timing" in p
                or any(type(p[k]) is not int or p[k] <= 0 for k in ("photons", "pilot_photons"))
                or any(len(p[k]) != len(basis[0]) for k in ("counts", "pilot_counts"))):
            raise ValueError("require calibrated balanced unit records at every wavelength")
        rows = p["counts"]+p["pilot_counts"]
        if any(len(r) != 4 or any(type(x) is not int or not 0 <= x <= 10**15 for x in r) for r in rows):
            raise ValueError("invalid quadrature counts")
        means.append(4*len(basis[0])*(p["photons"]+p["pilot_photons"]+2*F(dark)))
        totals.append(sum(map(sum, rows)))
    alpha = nextafter(float((F(str(frame["alpha"]))-F(str(label_alpha)))/n), 0.)
    with ctx.workprec(bits):
        orders = None
        if pair_error_ppm is None:
            labels = conditional_labels(means, totals, str(label_alpha), max_states=max_states)
            possible = labels["possible"]
        else:
            if any(p.get("direction_only") is not True for p in gates):
                raise ValueError("use independent phase directions with uncertain exposure means")
            orders = pair_orders(means, totals, str(label_alpha), relative_ppm=pair_error_ppm,
                                 max_orders=max_orders)
            possible = [sorted(set(col)) for col in zip(*orders)]
        report = dict(source=frame["source"], kind=frame["kind"], alpha=frame["alpha"],
                      label_alpha=label_alpha, gate_alpha=alpha, totals=totals, possible=possible, fits=[])
        if orders is not None:
            report.update(orders=[list(order) for order in orders], pair_error_ppm=pair_error_ppm)
        for gate, row in zip(gates, possible):
            fits = {}
            for j in row:
                phase = dict(gate, counts=gates[j]["counts"], pilot_counts=gates[j]["pilot_counts"])
                fits[j] = replay(basis=basis, phase=phase, alpha=alpha, bits=bits,
                                 power=frame["power"], floor_N=frame["floor_N"], source=frame["source"],
                                 kind=frame["kind"], unit_projection=frame.get("unit_projection", False))
            report["fits"].append(fits)
        # Keep ambiguity if a surviving edge cannot be evaluated. The
        # marginal label test alone carries the label exclusion budget.
        if any("force_N" not in fit for row in report["fits"] for fit in row.values()):
            return dict(report, status="unresolved")
        forces = []
        for k in range(2):
            matrix = [{j: arb(fit["force_N"][k]) for j, fit in row.items()} for row in report["fits"]]
            if orders is None:
                forces.append(edge_range(matrix, frame["weights"], possible, max_states=max_states))
            else:
                weights = [arb(str(x)) for x in frame["weights"]]
                values = [sum(w*row[i] for w, row, i in zip(weights, matrix, order))/sum(weights)
                          for order in orders]
                forces.append(min(x.lower() for x in values).union(max(x.upper() for x in values)))
        text, signs = render_force(forces, _real(frame["floor_N"]))
        status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
        return dict(report, status=status, force_N=text, signs=signs)


def solve(*, setup, **kwargs):
    """Return a JSON-compatible replay. Record indices in fit maps are strings."""
    try:
        from .line_force import prepare
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(status="missing_dependency", package="python-flint")
    result = analyze(basis=prepare(**setup), bits=setup.get("bits", 224), **kwargs)
    result["fits"] = [{str(j): v for j, v in row.items()} for row in result["fits"]]
    return result


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
