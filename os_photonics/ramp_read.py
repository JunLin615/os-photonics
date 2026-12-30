"""Recover a spectrum-weighted signed port difference from ramp exposures."""
from fractions import Fraction as F
from .ramp_counts import interval
from .ramp_curvature import coefficients


def solve(*, source, kind, states, risk, bias_modes, independent, equal_gain,
          dark_free, stationary, unsaturated):
    """Use per-state power densities and normalized ramp contrasts."""
    if not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured"):
        raise ValueError("provide a source and origin")
    result = dict(source=source, kind=kind, risk=risk, difference_W=None, status="unresolved")
    if not all(flag is True for flag in (independent, equal_gain, dark_free, stationary, unsaturated)):
        return dict(result, reason="conditional count assumptions unavailable")
    weights, frames, error = _geometry(states)
    if any("dark" in row for row in frames):
        raise ValueError("use ramp_dark for blocked frames")
    counts = [frame["ports"] for frame in frames]
    report = interval(weights=weights, counts=counts, risk=risk, bias_modes=bias_modes,
                      remainder=error)
    if report["bounds"] is None:
        return dict(result, reason="empty informative exposure")
    return dict(result, status="outer", difference_W=report["bounds"], estimate_W=report["center"],
                noise_W=report["noise"], bias_W=report["drift"], curvature_W=report["remainder"],
                sensitivities_W=list(map(float, weights)))


def _geometry(states):
    weights, frames, ids = [], [], set()
    error = F(0)
    for state in states:
        edges = state["edges_nm"]
        density = state["density_W_nm"]
        limit = F(state["curvature_per_nm2"])
        if len(edges) < 2 or limit < 0 or F(edges[0]) <= 0 or any(F(x) < 0 for x in density):
            raise ValueError("need positive wavelength and nonnegative density and curvature")
        rows = coefficients(edges=edges, knots=state["knots_nm"], density=density)
        if len(rows) != len(state["cells"]):
            raise ValueError("one pair of ramp exposures per cell required")
        for (x, y, rem), pair in zip(rows, state["cells"]):
            weights.extend([x, y])
            error += limit*rem
            for label in ("falling", "rising"):
                frame = pair[label]
                name = frame["id"]
                if not isinstance(name, str) or not name.strip() or name in ids:
                    raise ValueError("use distinct exposure IDs")
                ids.add(name)
                frames.append(frame)
    if not frames:
        raise ValueError("empty exposures")
    return weights, frames, error


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
