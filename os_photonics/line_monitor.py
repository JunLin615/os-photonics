"""Linear and quadratic complementary power monitors for dispersive force bounds."""
from decimal import Decimal, Inexact, localcontext
import json
from math import inf, nextafter, sqrt
import sys
from flint import arb, ctx
from .line_band import averages, hermite, affine_cost
from .radial_enclosure import _real
from .spectral_centroid import infer


def moments(*, source, kind, linear, quadratic, alpha, same_spectrum, calibrated_support, cubic=None):
    """Each channel dictionary supplies its own counts and detector parameters."""
    channels = 2 if cubic is None else 3
    if (same_spectrum is not True or calibrated_support is not True
            or type(alpha) not in (float, int) or not channels*1e-12 <= alpha < 1):
        raise ValueError("require a common calibrated spectral support and valid risk")

    def fit(channel):
        # Internal unitless coordinates t, 2t²-1 and t³ use the same splitter inversion.
        return infer(**channel, center_nm=2, half_nm=1, source=source, kind=kind, alpha=alpha/channels)

    a, b = fit(linear), fit(quadratic)
    if any(r["status"] != "outer_bound" for r in (a, b)):
        return dict(status="incompatible")
    lo, hi = a["normalized"]
    mean = max(abs(lo), abs(hi))
    second = min(1., nextafter((1+b["normalized"][1])/2, inf))
    if max(lo, -hi, 0.)**2 > second:
        return dict(status="incompatible")
    extra = {}
    if cubic is not None:
        c = fit(cubic)
        if c["status"] != "outer_bound":
            return dict(status="incompatible")
        lower = max(0., nextafter((1+b["normalized"][0])/2, -inf))
        extra.update(second=[lower, second], third=c["normalized"])
    return dict(status="bounded", normalized_mean=[lo, hi], mean_limit=mean, **extra,
                rms_limit=min(1., nextafter(sqrt(second), inf)))


def prepare(*, models, band):
    """One prescribed phase slope, one pair of radial profiles."""
    if len(models) != 2 or len(band["slopes_rad_nm"]) != 1:
        raise ValueError("require two models and one phase slope")
    with localcontext() as ctx_decimal:
        ctx_decimal.traps[Inexact] = True
        excursion = Decimal(band["half_nm"])*Decimal(band["slopes_rad_nm"][0])
    return [dict(averages(**band, **m, centroid_half_nm=band["half_nm"], polynomial=True)[0],
                 offset_rad=band["offset_rad"], excursion_rad=str(excursion))
            for m in models]


def transport_cost(*, coefficients_N, normalized_distance):
    """Bound the change of the polynomial average for W1 on [-1, 1]."""
    distance = _real(normalized_distance)
    if not 0 <= distance <= 2:
        raise ValueError("require a normalized spectral transport bound in [0, 2]")
    # Each T_j has range [-1,1] and |T'_j| <= j^2.
    return sum(abs(c)*min(arb(2), (j*j*distance).upper())
               for j, c in enumerate(coefficients_N))


def replay(*, basis, floor_N, bits=224, extra_phase_rad=None, normalized_distance=None, **frame):
    if len(basis) != 2 or type(bits) is not int or not 96 <= bits <= 512:
        raise ValueError("require two profiles and supported precision")
    if normalized_distance is not None and extra_phase_rad is not None:
        raise ValueError("phase uncertainty requires target spectrum moments")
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
            value = fit["force_N"]
            if "third" in limits:
                mean, second, third = [arb(lo).union(arb(hi)) for lo, hi in
                                       (limits["normalized_mean"], limits["second"], limits["third"])]
                a, b, c, d, *higher = row["coefficients_N"]
                residual = row["remainder_N"]+sum(abs(v) for v in higher)
                measured = (a+(b-3*d)*mean+c*(2*second-1)+4*d*third+arb(0, residual))
                if not value.overlaps(measured):
                    return dict(out, status="incompatible", reason="force bounds disjoint")
                value = value.intersection(measured)
            if normalized_distance is not None:
                # The computed interval contains the monitor polynomial
                # average expanded by one uniform remainder. Transfer
                # that polynomial, reserving the remainder for the target.
                cost = transport_cost(coefficients_N=row["coefficients_N"],
                                      normalized_distance=normalized_distance)
                out.setdefault("transport_cost_N", []).append(cost.str(more=True))
                value += arb(0, cost)
            if extra_phase_rad is not None:
                cost = affine_cost(coefficients_N=row["coefficients_N"], remainder_N=row["remainder_N"],
                                   offset_rad=row["offset_rad"], excursion_rad=row["excursion_rad"],
                                   error_rad=extra_phase_rad, bits=bits,
                                   mean_interval=list(map(str, limits["normalized_mean"])),
                                   rms_limit=str(limits["rms_limit"]))
                out.setdefault("phase_cost_N", []).append(cost.str(more=True))
                value += arb(0, cost)
            values.append(value)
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
