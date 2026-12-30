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
