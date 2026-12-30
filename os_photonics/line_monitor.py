"""Linear and quadratic complementary power monitors for dispersive force bounds."""
import json
from math import inf, nextafter, sqrt
import sys
from flint import arb, ctx
from .line_band import averages, hermite
from .radial_enclosure import _real
from .spectral_centroid import infer


def moments(*, source, kind, linear, quadratic, alpha, same_spectrum, calibrated_support):
    """Each channel dictionary supplies its own counts and detector parameters."""
    if (same_spectrum is not True or calibrated_support is not True
            or type(alpha) not in (float, int) or not 2e-12 <= alpha < 1):
        raise ValueError("require a common calibrated spectral support and valid risk")

    def fit(channel):
        # Internal unitless coordinates t and 2t²-1 use the same splitter inversion.
        return infer(**channel, center_nm=2, half_nm=1, source=source, kind=kind, alpha=alpha/2)

    a, b = fit(linear), fit(quadratic)
    if any(r["status"] != "outer_bound" for r in (a, b)):
        return dict(status="incompatible")
    lo, hi = a["normalized"]
    mean = max(abs(lo), abs(hi))
    second = min(1., nextafter((1+b["normalized"][1])/2, inf))
    if max(lo, -hi, 0.)**2 > second:
        return dict(status="incompatible")
    return dict(status="bounded", normalized_mean=[lo, hi], mean_limit=mean,
                rms_limit=min(1., nextafter(sqrt(second), inf)))


def prepare(*, models, band):
    """One prescribed phase slope, one pair of radial profiles."""
    if len(models) != 2 or len(band["slopes_rad_nm"]) != 1:
        raise ValueError("require two models and one phase slope")
    return [averages(**band, **m, centroid_half_nm=band["half_nm"], polynomial=True)[0]
            for m in models]


def replay(*, basis, floor_N, bits=224, **frame):
    if len(basis) != 2 or type(bits) is not int or not 96 <= bits <= 512:
        raise ValueError("require two profiles and supported precision")
    limits = moments(**frame)
    out = dict(source=frame["source"], kind=frame["kind"], alpha=frame["alpha"], limits=limits)
    if limits["status"] != "bounded":
        return dict(out, status=limits["status"])
    if not limits["mean_limit"] < limits["rms_limit"] < 1:
        return dict(out, status="unresolved", reason="moment domain")
    with ctx.workprec(bits):
        floor = _real(floor_N)
        if not floor >= 0:
            raise ValueError("negative force floor")
        values = []
        for row in basis:
            fit = hermite(coefficients_N=row["coefficients_N"], remainder_N=row["remainder_N"],
                          mean_limit=str(limits["mean_limit"]), rms_limit=str(limits["rms_limit"]),
                          bits=bits)
            if fit["status"] != "bounded":
                return dict(out, status="unresolved", reason=fit["reason"])
            values.append(fit["force_N"])
        signs = [1 if v > floor else -1 if v < -floor else 0 for v in values]
        status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
        return dict(out, status=status, signs=signs, force_N=[v.str(more=True) for v in values])


def solve(*, setup, frames):
    if not frames:
        raise ValueError("require at least one frame")
    basis = prepare(**setup)
    return [replay(**frame, basis=basis, bits=setup["band"].get("bits", 224)) for frame in frames]


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
