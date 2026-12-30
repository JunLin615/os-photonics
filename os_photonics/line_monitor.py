"""Linear and quadratic complementary power monitors for dispersive force bounds."""
from decimal import Decimal, Inexact, localcontext
import json
from math import inf, nextafter, sqrt
import sys
from flint import arb, ctx
from .line_band import averages, hermite, affine_cost
from .radial_enclosure import _real
from .spectral_centroid import infer


sides_order = ("sign", "absolute", "signed_second")


def transition_errors(*, half_width, gap):
    """Suprema of |t|^k (1-|t|/half_width)_+ for k=0,1,2."""
    if not all(type(x) in (float, int) and 0 <= x <= 1 for x in (half_width, gap)):
        raise ValueError("require normalized transition and support gap in [0,1]")
    if gap >= half_width:
        return [0., 0., 0.]
    errors = []
    for k in range(3):
        peak = max(gap, half_width*k/(k+1))
        errors.append(min(1., nextafter(peak**k*(1-peak/half_width)+2e-15, inf)))
    return errors


def moments(*, source, kind, linear, quadratic, alpha, same_spectrum, calibrated_support,
            cubic=None, sides=None, transition=None):
    """Each channel dictionary supplies its own counts and detector parameters."""
    channels = 2 if cubic is None else 3
    if transition is not None and sides is None:
        raise ValueError("a center transition requires side monitors")
    if sides is not None:
        if cubic is None or set(sides) != set(sides_order):
            raise ValueError("require a cubic monitor and all three side channels")
        channels += 3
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
    if sides is not None:
        inputs = {key: fit(data) for key, data in sides.items()}
        if any(r["status"] != "outer_bound" for r in inputs.values()):
            return dict(status="incompatible")
        extra["sides"] = {key: r["normalized"] for key, r in inputs.items()}
        if transition is not None:
            for key, error in zip(sides_order, transition_errors(**transition)):
                low, high = extra["sides"][key]
                if key != "absolute":
                    low = max(-1., nextafter(low-error, -inf))
                extra["sides"][key] = [low, min(1., nextafter(high+error, inf))]
        # Split any mass at t=0 equally. On each side the moments
        # of |t| satisfy M0 >= M1 >= M2 and M1² <= M0 M2.
        sign, absolute, signed_second = [arb(a).union(arb(b)) for a, b in
                                         (extra["sides"][key] for key in sides_order)]
        for direction in (-1, 1):
            mass = 1+direction*sign
            first = absolute+direction*arb(lo).union(arb(hi))
            square = arb(lower).union(arb(second))+direction*signed_second
            if square < 0 or square > first or first > mass or first*first > mass*square:
                return dict(status="incompatible")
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


def implied_sides(limits):
    """Outer bounds for E[sign(t)t^k], k=0,1,2, from three ordinary moments."""
    m, v, w = [arb(lo).union(arb(hi)) for lo, hi in
               (limits["normalized_mean"], limits["second"], limits["third"])]
    intervals = [arb(0, 1), arb(0).union(arb(1)), arb(0, 1)]
    for side in (1, -1):
        # z=side*t. Q=(1-z)(z+h)^2 bounds the residual of
        # H_k=-z^k+2(z+h)^2/(1+h)^2 on each half of [-1,1].
        mean = side*m
        for j in range(8, 13):
            h = arb(j)/40
            square = v+2*h*mean+h*h
            slack = square-side*w-2*h*v-h*h*mean
            if slack < 0:
                return None
            factor = 2/(1+h)**2
            ratios = [(-1, (1+2*h)/h**2), (-1, 1/(4*h*(1+h))), (-2, 0)]
            for k, power in enumerate((arb(1), mean, v)):
                lo, hi = ratios[k]
                residual = arb(lo).union(arb(hi))*slack.nonnegative_part()
                bound = side**(k+1)*(-power+factor*(square+residual))
                if not intervals[k].overlaps(bound):
                    return None
                intervals[k] = intervals[k].intersection(bound)
    return {key: [nextafter(float(a.lower()), -inf), nextafter(float(a.upper()), inf)]
            for key, a in zip(sides_order, intervals)}


def blurred_moments(limits, mixing_range, conditional_errors=None, bias_range=None):
    """Moments of (1-q)t+qU for bounded conditional raw moments of U."""
    if "third" not in limits or len(mixing_range) != 2:
        raise ValueError("require three moment channels and two mixing bounds")
    start, end = map(_real, mixing_range)
    if not (start >= 0 and end <= 1 and Decimal(mixing_range[0]) <= Decimal(mixing_range[1])):
        raise ValueError("require ordered mixing fractions in [0,1]")
    m, v, w = [arb(lo).union(arb(hi)) for lo, hi in
               (limits["normalized_mean"], limits["second"], limits["third"])]
    q = start.union(end)
    a = 1-q

    def endpoints(ball):
        return [max(-1., nextafter(float(ball.lower()), -inf)),
                min(1., nextafter(float(ball.upper()), inf))]

    first_raw, second_raw, third_raw = a*m, a**2*v+q**2/3, a**3*w+a*q**2*m
    if bias_range is not None:
        if "sides" not in limits or len(bias_range) != 2 or conditional_errors is not None:
            raise ValueError("require side monitors and a single signed bias model")
        left, right = map(_real, bias_range)
        if not (3*left >= -1 and 3*right <= 1 and Decimal(bias_range[0]) <= Decimal(bias_range[1])):
            raise ValueError("require signed bias bounds within [-1/3,1/3]")
        bias = left.union(right)
        sign, absolute, signed_second = [arb(lo).union(arb(hi)) for lo, hi in
                                         (limits["sides"][k] for k in sides_order)]
        first_raw += q*bias*sign
        second_raw += 2*a*q*bias*absolute
        third_raw += bias*(3*a**2*q*signed_second+3*q**3*sign/5)
    if conditional_errors is not None:
        errors = list(map(_real, conditional_errors))
        if len(errors) != 3 or not all(e >= 0 for e in errors):
            raise ValueError("require three nonnegative conditional moment errors")
        e1, e2, e3 = errors
        # Bound mixed errors by E|t| <= sqrt(E[t²]) and E[t²].
        rms = v.upper().sqrt()
        first_raw += arb(0, abs(q)*e1)
        second_raw += arb(0, 2*abs(a*q)*rms*e1+abs(q**2)*e2)
        third_raw += arb(0, 3*abs(a**2*q)*v.upper()*e1+3*abs(a*q**2)*rms*e2+abs(q**3)*e3)
    mean = endpoints(first_raw)
    second = endpoints(second_raw)
    second[0] = max(0., second[0])
    third = endpoints(third_raw)
    return dict(status="bounded", normalized_mean=mean, mean_limit=max(map(abs, mean)),
                second=second, third=third, rms_limit=min(1., nextafter(sqrt(second[1]), inf)))


def replay(*, basis, floor_N, bits=224, extra_phase_rad=None, normalized_distance=None,
           mixing_range=None, conditional_errors=None, bias_range=None, **frame):
    if len(basis) != 2 or type(bits) is not int or not 96 <= bits <= 512:
        raise ValueError("require two profiles and supported precision")
    if normalized_distance is not None and (extra_phase_rad is not None or mixing_range is not None):
        raise ValueError("use one transport model and target moments for phase uncertainty")
    if bias_range is None and frame.get("sides") is not None:
        raise ValueError("supply both signed bias bounds and side channels")
    if (conditional_errors is not None or bias_range is not None) and mixing_range is None:
        raise ValueError("conditional moments require a mixing range")
    limits = moments(**frame)
    out = dict(source=frame["source"], kind=frame["kind"], alpha=frame["alpha"], limits=limits)
    if limits["status"] != "bounded":
        return dict(out, status=limits["status"])
    if mixing_range is not None:
        with ctx.workprec(bits):
            if bias_range is not None and "sides" not in limits:
                inferred = implied_sides(limits)
                if inferred is None:
                    return dict(out, status="incompatible", reason="side moments")
                out["implied_sides"] = inferred
                limits = dict(limits, sides=inferred)
            limits = blurred_moments(limits, mixing_range, conditional_errors, bias_range)
        out["target_limits"] = limits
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
