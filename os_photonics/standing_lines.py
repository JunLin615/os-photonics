"""Per-line counter-wave power ratios and mean axial force in vacuum."""
from decimal import Decimal
from flint import arb, ctx
from .radial_enclosure import _real


def _fraction(reverse, forward, threshold):
    # Invert conditional binomial tails. Keep the outside endpoint
    # if a ball overlaps the threshold. Counts of zero omit the log.
    total = reverse+forward
    if not total:
        return None
    peak = arb(reverse)/total

    def edge(end):
        inside, outside = peak, arb(end)
        for _ in range(72):
            p = (inside+outside)/2
            cost = arb(0)
            if reverse:
                cost += reverse*(peak/p).log()
            if forward:
                cost += forward*((1-peak)/(1-p)).log()
            if cost > threshold:
                outside = p
            elif cost <= threshold:
                inside = p
            else:
                break
        return outside

    return edge(0), edge(1)


def power_ratios(*, counts, relative_gain, alpha, zero_dark, independent_poisson,
                 simultaneous, unsaturated, power_calibrated, bits=224):
    """Return Arb power ratios, reverse over forward, ordered by line.

    Each row contains [forward, reverse] counts. The gain pair bounds
    reverse detector counts per watt relative to forward per line.
    One risk budget covers both tails of all rows.
    """
    if (not counts or any(len(pair) != 2 or any(type(n) is not int or not 0 <= n <= 10**12
                                                for n in pair) for pair in counts)
            or type(bits) is not int or not 96 <= bits <= 512 or len(relative_gain) != 2
            or not all(x is True for x in (zero_dark, independent_poisson, simultaneous,
                                            unsaturated, power_calibrated))):
        raise ValueError("require paired unsaturated independent zero-dark count data")
    with ctx.workprec(bits):
        g, h = map(_real, relative_gain)
        risk = _real(alpha)
        if not (0 < risk < 1 and 0 < g and Decimal(relative_gain[0]) <= Decimal(relative_gain[1])):
            raise ValueError("invalid risk or relative gain interval")
        threshold = (2*len(counts)/risk).log()
        result = []
        for forward, reverse in counts:
            interval = _fraction(reverse, forward, threshold)
            if interval is None or not interval[1] < 1:
                return dict(status="unresolved", ratios=[])
            lo, hi = interval
            result.append((lo/((1-lo)*h)).union(hi/((1-hi)*g)))
        return dict(status="bounded", ratios=result)


def force(*, basis, ratios, bits=224):
    """Sum forces for independent lines with counter i sqrt(power ratio).

    Supply one pair (F(0), F(i)) in N per line, already scaled to
    that line's forward irradiance. Positive spin and fixed lab frame.
    """
    if (not ratios or len(basis) != len(ratios) or any(len(row) != 2 for row in basis)
            or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require one basis and power ratio per line")
    with ctx.workprec(bits):
        total = arb(0)
        for (a, b), p in zip(basis, ratios):
            if not all(isinstance(x, arb) and x.is_finite() for x in (a, b, p)) or p < 0:
                raise ValueError("require finite force balls and physically possible ratios")
            total += a*(1-p)+b*p.nonnegative_part().sqrt()
        if not total.is_finite():
            raise ArithmeticError("unresolved ratio or force")
        return total


def dark_ratios(*, counts, dark_counts, efficiency_error, alpha, equal_exposure,
                independent_poisson, simultaneous, unsaturated, power_calibrated,
                stable_dark, bits=224, contrast=False):
    """Equal-duration shuttered repeats and independent relative arm errors.

    Signal means scale with power by the same nominal factor per line,
    times independent factors in [1-error, 1+error].
    """
    if (type(contrast) is not bool or not counts or len(counts) != len(dark_counts)
            or any(len(pair) != 2 or any(type(n) is not int or not 0 <= n <= 10**12
                                         for n in pair) for data in (counts, dark_counts)
                   for pair in data)
            or type(bits) is not int or not 96 <= bits <= 512
            or not all(x is True for x in (equal_exposure, independent_poisson, simultaneous,
                                            unsaturated, power_calibrated, stable_dark))):
        raise ValueError("require aligned light and dark exposures")
    with ctx.workprec(bits):
        err, risk = map(_real, (efficiency_error, alpha))
        if not (0 < risk < 1 and 0 <= err < 1):
            raise ValueError("invalid risk or efficiency error")
        t = (8*len(counts)/risk).log()
        gain = (1+err)/(1-err)

        def mean(k):
            # Poisson Chernoff cost >= (k-mu)^2 / (2 max(k,mu)).
            return (k-(2*k*t).sqrt()).union(k+t+(2*k*t+t*t).sqrt()).nonnegative_part()

        result = []
        for light, dark in zip(counts, dark_counts):
            if contrast:
                q = _contrast(light, dark, (40*len(counts)/risk).log(),
                              (20*len(counts)/(9*risk)).log())
                if q is None:
                    return dict(status="unresolved", ratios=[])
                result.append(q*gain.union(1/gain))
                continue
            a, b = [mean(k)-mean(d) for k, d in zip(light, dark)]
            if not a > 0 or b < 0:
                return dict(status="unresolved", ratios=[])
            result.append(b.nonnegative_part()/a*gain.union(1/gain))
        return dict(status="bounded", ratios=result)


def _contrast(light, dark, upper_cost, cost):
    # At the fixed true count ratio q, B - q A is centered. Bound each
    # variance by the sum of light and dark mean upper bounds.
    def variance(k, d):
        return sum(x+upper_cost+(2*x*upper_cost+upper_cost**2).sqrt() for x in (k, d))

    a, b = [x-y for x, y in zip(light, dark)]
    if a <= 0:
        return None
    va, vb = [variance(x, y) for x, y in zip(light, dark)]
    q0 = arb(b)/a
    # sqrt(vb+q^2 va) has Lipschitz constant sqrt(va).
    # Bound the largest weight by 1+|q0|+|q-q0|.
    denominator = a-(2*cost*va).sqrt()-cost/3
    if not denominator > 0:
        return None
    width = ((2*cost*(vb+q0*q0*va)).sqrt()+cost*(1+abs(q0))/3)/denominator
    interval = q0+arb(0, width)
    return None if interval < 0 else interval.nonnegative_part()


def referenced_ratios(*, reference, alpha, bits=224, efficiency_error, **power):
    """Calibrate each reverse/forward gain from repeated shuttered reference pairs.

    Reference repeats use the signal's statistical and exposure assumptions.
    Supply ratio_error for a near-balanced reference, or reciprocity_error
    bounding deviation from one of the product of aggregate power ratios
    before and after a swap. Use stable arm gains for all repeats.
    """
    swapped = "reciprocity_error" in reference
    keys = {"counts", "dark_counts", "stable_gain"}
    keys.update({"swapped_counts", "swapped_dark_counts", "reciprocity_error"}
                if swapped else {"ratio_error"})
    if (set(reference) != keys or reference["stable_gain"] is not True
            or power.get("contrast") is not True or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require stable gain and independent Poisson contrast data")
    count = len(power["counts"])
    exposures = [(reference["counts"], reference["dark_counts"])]
    if swapped:
        exposures.append((reference["swapped_counts"], reference["swapped_dark_counts"]))
    for light, dark in exposures:
        if (not 1 <= len(light) <= 64 or len(light) != len(dark)
                or any(len(matrix) != count for data in (light, dark) for matrix in data)
                or any(len(row) != 2 or any(type(v) is not int or not 0 <= v <= 10**12 for v in row)
                       for data in (light, dark) for matrix in data for row in matrix)):
            raise ValueError("require aligned reference light and dark repeats")
    with ctx.workprec(bits):
        error = reference["reciprocity_error" if swapped else "ratio_error"]
        risk, e, d = map(_real, (alpha, efficiency_error, error))
        if not (0 < risk < 1 and 0 <= e < 1 and 0 <= d < 1):
            raise ValueError("invalid risk or calibration uncertainty")
        # Compute the decimal share exactly before the standard contrast fit.
        from decimal import localcontext, Inexact
        with localcontext() as context:
            context.traps[Inexact] = True
            share = str(Decimal(alpha)*3/4)
        measured = dark_ratios(**power, alpha=share, efficiency_error=0, bits=bits)
        if measured["status"] != "bounded":
            return measured
        gain = (1+e)/(1-e)
        prior = gain.union(1/gain)
        result = []
        for i, value in enumerate(measured["ratios"]):
            q = arb(1)
            size = count*len(exposures)
            for exposure in exposures:
                pairs = [[sum(column) for column in zip(*(matrix[i] for matrix in data))]
                         for data in exposure]
                part = _contrast(*pairs, (160*size/risk).log(), (80*size/(9*risk)).log())
                if part is None:
                    return dict(status="unresolved", ratios=[])
                q *= part
            denominator = arb(1)+arb(0, d)
            if not denominator > 0:
                return dict(status="unresolved", ratios=[])
            calibrated = q/denominator
            if swapped:
                calibrated = calibrated.nonnegative_part().sqrt()
            if not calibrated.overlaps(prior):
                return dict(status="incompatible", ratios=[])
            inferred = calibrated.intersection(prior)
            if not inferred > 0:
                return dict(status="unresolved", ratios=[])
            result.append(value/inferred)
        return dict(status="bounded", ratios=result)
