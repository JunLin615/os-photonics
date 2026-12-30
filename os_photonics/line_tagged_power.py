"""Uncertain two-gate ordering and counter power, with independent phase readout."""
import json
import sys

from .line_tag_clock import assignments


def replay(*, basis, frame, calibration, relative_limit, matched_power_weights,
           independent_phase_monitor, bits=224):
    from flint import arb, ctx
    from .line_power_motion import analyze
    from .line_readback import render_force
    from .radial_enclosure import _real

    if (len(frame["phases"]) != 2 or len(frame["weights"]) != 2 or type(bits) is not int
            or not 96 <= bits <= 512 or any(frame.get(k) is not None for k in
                    ("boundary_ranges_s", "nominal_window_s", "weight_ranges"))):
        raise ValueError("require two fixed-weight gates and valid precision")
    options = assignments(**calibration)
    report = dict(assignments=options, source=frame["source"], kind=frame["kind"],
                  relative_limit=relative_limit, alpha=frame["alpha"])
    if not options:
        return dict(report, status="incompatible")
    with ctx.workprec(bits):
        for opt in options:
            ordered = dict(frame, phases=[frame["phases"][j] for j in opt["order"]])
            opt["result"] = analyze(basis=basis, frame=ordered, relative_limit=relative_limit,
                                    matched_power_weights=matched_power_weights,
                                    independent_phase_monitor=independent_phase_monitor, bits=bits, sharp=True)
        # Do not use statistical force results to prune clock hypotheses.
        outcomes = [opt["result"] for opt in options]
        if all(r["status"] == "incompatible" for r in outcomes):
            return dict(report, status="incompatible")
        if any("force_N" not in r for r in outcomes):
            return dict(report, status="unresolved")
        hull = [arb(row[0]).union(arb(row[-1])) for row in zip(*(r["force_N"] for r in outcomes))]
        text, signs = render_force(hull, _real(frame["floor_N"]))
        status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
        return dict(report, status=status, signs=signs, force_N=text)


def solve(*, setup, **kwargs):
    try:
        from .line_force import prepare
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(status="missing_dependency", package="python-flint")
    return replay(basis=prepare(**setup), bits=setup.get("bits", 224), **kwargs)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
