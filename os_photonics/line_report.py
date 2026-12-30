"""Compare the sign diagnostic to a separate user-specified force floor."""
import json
import sys


def solve(*, model, setup, frame, instrument_floor_N):
    """Replay a single acquisition. Return per-force magnitude classifications."""
    if model not in ("continuous", "discrete"):
        raise ValueError("require continuous or discrete spectral data")
    try:
        from flint import arb, ctx
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(status="missing_dependency", package="python-flint")
    from .radial_enclosure import _real
    if model == "continuous":
        from .line_monitor import solve as evaluate
    else:
        from .line_force import solve as evaluate
    with ctx.workprec(224):
        floor = _real(instrument_floor_N)
        if not floor > 0:
            raise ValueError("require a positive instrument floor in N")
        result, = evaluate(setup=setup, frames=[frame])
        out = dict(status=result["status"], model=model, sign_test=result,
                   instrument_floor_N=instrument_floor_N, magnitude=[])
        for raw in result.get("force_N", []):
            value = abs(arb(raw))
            out["magnitude"].append("below" if value < floor else
                                    "above" if value > floor else "unresolved")
        return out


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
