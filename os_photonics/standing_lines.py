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
    return _invert(a, b, va, vb, cost)


def _invert(a, b, va, vb, cost):
    q0 = arb(b)/a
    # sqrt(vb+q^2 va) has Lipschitz constant sqrt(va).
    # Bound the largest weight by 1+|q0|+|q-q0|.
    denominator = a-(2*cost*va).sqrt()-cost/3
    if not denominator > 0:
        return None
    width = ((2*cost*(vb+q0*q0*va)).sqrt()+cost*(1+abs(q0))/3)/denominator
    interval = q0+arb(0, width)
    return None if interval < 0 else interval.nonnegative_part()


def _signal_risk(alpha):
    from decimal import localcontext, Inexact
    with localcontext() as context:
        context.traps[Inexact] = True
        return str(Decimal(alpha)*3/4)


def _validate_epoch(light, dark, count):
    if (not 1 <= len(light) <= 64 or len(light) != len(dark)
            or any(len(matrix) != count for data in (light, dark) for matrix in data)
            or any(len(row) != 2 or any(type(v) is not int or not 0 <= v <= 10**12 for v in row)
                   for data in (light, dark) for matrix in data for row in matrix)):
        raise ValueError("require aligned reference light and dark repeats")


def referenced_ratios(*, reference, alpha, bits=224, efficiency_error, **power):
    """Calibrate each reverse/forward gain from repeated shuttered reference pairs.

    Reference repeats use the signal's statistical and exposure assumptions.
    Supply ratio_error for a near-balanced reference, or reciprocity_error
    bounding deviation from one of the product of aggregate power ratios
    before and after a swap. Use stable arm gains for all repeats.
    """
    method = reference.get("method")
    if method not in (None, "paired", "weighted", "split_bound"):
        raise ValueError("unknown reference pairing method")
    swapped = "reciprocity_error" in reference or method is not None
    keys = {"counts", "dark_counts", "stable_gain"}
    keys.update({"swapped_counts", "swapped_dark_counts", "reciprocity_error"}
                if swapped else {"ratio_error"})
    if method:
        keys.remove("reciprocity_error")
        keys.update({"method", "exact_exchange"})
        if method in ("weighted", "split_bound"):
            keys.update({"brightness", "brightness_error"})
    if (set(reference) != keys or reference["stable_gain"] is not True
            or power.get("contrast") is not True or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require stable gain and independent Poisson contrast data")
    count = len(power["counts"])
    exposures = [(reference["counts"], reference["dark_counts"])]
    if swapped:
        exposures.append((reference["swapped_counts"], reference["swapped_dark_counts"]))
    for light, dark in exposures:
        _validate_epoch(light, dark, count)
    with ctx.workprec(bits):
        if method:
            if reference["exact_exchange"] is not True or len(exposures[0][0]) != len(exposures[1][0]):
                raise ValueError("require one matched exposure per swap")
            error = reference.get("brightness_error", 0)
        else:
            error = reference["reciprocity_error" if swapped else "ratio_error"]
        risk, e, d = map(_real, (alpha, efficiency_error, error))
        if not (0 < risk < 1 and 0 <= e < 1 and 0 <= d < 1):
            raise ValueError("invalid risk or calibration uncertainty")
        # Compute the decimal share exactly before the standard contrast fit.
        share = _signal_risk(alpha)
        measured = dark_ratios(**power, alpha=share, efficiency_error=0, bits=bits)
        if measured["status"] != "bounded":
            return measured
        gain = (1+e)/(1-e)
        prior = gain.union(1/gain)
        result = []
        for i, value in enumerate(measured["ratios"]):
            if method:
                estimated = _paired_gain(reference, exposures, i, count, risk, prior, d)
                if estimated is None:
                    return dict(status="unresolved", ratios=[])
                if not estimated.overlaps(prior):
                    return dict(status="incompatible", ratios=[])
                inferred = estimated.intersection(prior)
                if not inferred > 0:
                    return dict(status="unresolved", ratios=[])
                result.append(value/inferred)
                continue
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


def _paired_gain(ref, exposures, i, count, risk, prior, error):
    n = len(exposures[0][0])
    if ref["method"] == "paired":
        size = 2*n*count
        limit = prior
        for j in range(n):
            gain2 = arb(1)
            for light, dark in exposures:
                q = _contrast(light[j][i], dark[j][i], (160*size/risk).log(),
                              (80*size/(9*risk)).log())
                if q is None:
                    return None
                gain2 *= q
            gain = gain2.nonnegative_part().sqrt()
            if not limit.overlaps(gain):
                # Return a disjoint interval for the caller's compatibility check.
                return arb(-1)
            limit = limit.intersection(gain)
        return limit

    factors = list(map(_real, ref["brightness"]))
    if len(factors) != n or not all(v > 0 for v in factors):
        raise ValueError("require one positive swapped brightness per pair")
    # Normalize deterministic inverse brightness weights to at most one.
    scale = min([arb(1)]+[v.lower() for v in factors])
    tighten = ref["method"] == "split_bound"
    cost = ((640 if tighten else 320)*n*count/risk).log()
    net = [arb(0), arb(0)]
    variance = [arb(0), arb(0)]
    for side, (light, dark) in enumerate(exposures):
        for j, factor in enumerate(factors):
            w = scale/factor if side else scale
            for k in (0, 1):
                x, y = light[j][i][k], dark[j][i][k]
                net[k] += w*(x-y)
                variance[k] += w*w*sum(v+cost+(2*v*cost+cost*cost).sqrt() for v in (x, y))
    if not net[0] > 0:
        return None
    ratio = _invert(*net, *variance, (80*count/(9*risk)).log())
    # Relative errors in the brightness can move the weighted ratio
    # from one to between 1-error and 1/(1-error), regardless of split.
    if ratio is None:
        return None
    correction = (1-error).union(1/(1-error))
    if tighten:
        # At nominal inverse brightness weight the physical ratio of
        # each pair is (r+1+delta)/(1+(1+delta)r). Enclose r from
        # the same simultaneous count event used for the variances.
        light, dark = exposures[0]
        maximum = arb(0)

        def mean(k):
            upper = k+cost+(2*k*cost+cost**2).sqrt()
            return (k-(2*k*cost).sqrt()).union(upper).nonnegative_part()

        for j in range(n):
            a, b = [mean(x)-mean(y) for x, y in zip(light[j][i], dark[j][i])]
            if not (a > 0 and b >= 0 and prior > 0):
                break
            r = b/a/prior
            denominator = 1+(1-error)*r.lower()
            if not denominator > 0:
                break
            deviation = (error*abs(1-r)/denominator).upper()
            if deviation > maximum:
                maximum = deviation
        else:
            if maximum < 1:
                refined = arb(1)+arb(0, maximum)
                if refined > 0:
                    correction = correction.intersection(1/refined)
    return ratio*correction


def timed_ratios(*, calibration, alpha, bits=224, efficiency_error, **power):
    """Interpolate log arm gain between two balanced reference epochs.

    Calibration times relative to the signal are in seconds. Repeats
    must share the exact same gain within each epoch unless support_s
    bounds all exposure times and the two input traces are proportional.
    """
    gates = "support_s" in calibration
    keys = {"before", "after", "curvature_s2", "balanced"}
    keys.update({"support_s", "proportional"} if gates else {"fixed_per_epoch"})
    translated = gates and "translated_half_s" in calibration
    centroids = gates and "centroid_offset_s" in calibration
    if centroids:
        if translated:
            raise ValueError("choose centroid or translated exposure weights")
        keys.update({"centroid_offset_s", "centroid_error_s"})
    if translated:
        keys.update({"translated_half_s", "same_weights"})
        if calibration.get("same_weights") is not True:
            raise ValueError("require identical normalized forward count weights")
    if (set(calibration) != keys or calibration["balanced"] is not True
            or calibration["proportional" if gates else "fixed_per_epoch"] is not True
            or power.get("contrast") is not True or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require balanced references with calibrated timing")
    count = len(power["counts"])
    epochs = [calibration[k] for k in ("before", "after")]
    for epoch in epochs:
        if set(epoch) != {"time_s", "counts", "dark_counts"}:
            raise ValueError("expected timed reference counts")
        light, dark = epoch["counts"], epoch["dark_counts"]
        _validate_epoch(light, dark, count)
    with ctx.workprec(bits):
        first, last = [_real(x["time_s"]) for x in epochs]
        risk, e, bound = map(_real, (alpha, efficiency_error, calibration["curvature_s2"]))
        if not (first < 0 < last and bound >= 0 and 0 < risk < 1 and 0 <= e < 1):
            raise ValueError("invalid timing, curvature or risk")
        share = _signal_risk(alpha)
        if gates:
            if translated:
                width = _real(calibration["translated_half_s"])
                if not width >= 0:
                    raise ValueError("require a nonnegative translated half width")
                # For H(t) = log integral exp(h(t+u)) dw(u),
                # H'' = E_t[h''] + Var_t[h'] under the tilted weights.
                bound += (bound*width)**2
            widths = list(map(_real, calibration["support_s"]))
            if len(widths) != 3 or not all(w >= 0 for w in widths):
                raise ValueError("require three nonnegative gate half widths")
            a, b, c = widths
            if not (first+a < -b and b < last-c):
                raise ValueError("require strictly separated exposure windows")
            if centroids:
                # A mean value time exists in each reference support.
                # Their log secant bounds h' somewhere between them.
                separation = last-c-first-a
                span = last+c-first+a
                offsets = list(map(_real, calibration["centroid_offset_s"]))
                errors = list(map(_real, calibration["centroid_error_s"]))
                if (len(offsets) != 3 or len(errors) != 3 or
                        not all(eps >= 0 and abs(mu)+eps <= w for mu, eps, w
                                in zip(offsets, errors, widths))):
                    raise ValueError("require three centroid intervals within supports")
                first += offsets[0]-offsets[1]
                last += offsets[2]-offsets[1]
                a, b, c = errors
            # The interpolation weight on the last reference increases
            # with signal time and decreases with either reference time.
            weights = [(-b-first-a)/(last+c-first-a), (b-first+a)/(last-c-first+a)]
            margin = (-first+a+b)*(last+c+b)*bound/2
        signal = dark_ratios(**power, alpha=share, efficiency_error=0, bits=bits)
        if signal["status"] != "bounded":
            return signal
        prior = (1+e)/(1-e)
        prior = prior.union(1/prior)
        ratios = []
        for i, observed in enumerate(signal["ratios"]):
            logs = []
            for epoch in epochs:
                pair = [[sum(column) for column in zip(*(m[i] for m in epoch[key]))]
                        for key in ("counts", "dark_counts")]
                gain = _contrast(*pair, (320*count/risk).log(), (160*count/(9*risk)).log())
                if gain is None or not gain > 0:
                    return dict(status="unresolved", ratios=[])
                logs.append(gain.log())
            if gates:
                lo, hi = [(1-w)*logs[0]+w*logs[1] for w in weights]
                estimate = lo.union(hi)+arb(0, margin)
                if centroids:
                    slope = abs(logs[1]-logs[0])/separation + bound*span
                    # Jensen and Hoeffding around the forward-count
                    # centroid give a one-sided log averaging correction.
                    def bias(w):
                        return arb(0, bound*w*w/2) + arb(0).union((slope*w)**2/2)

                    left, signal_bias, right = map(bias, widths)
                    ref_bias = [(1-w)*left+w*right for w in weights]
                    estimate += signal_bias-ref_bias[0].union(ref_bias[1])
                inferred = estimate.exp()
            else:
                center = (last*logs[0]-first*logs[1])/(last-first)
                inferred = (center+arb(0, -first*last*bound/2)).exp()
            if not inferred.is_finite():
                return dict(status="unresolved", ratios=[])
            if not prior.overlaps(inferred):
                return dict(status="incompatible", ratios=[])
            gain = prior.intersection(inferred)
            if not gain > 0:
                return dict(status="unresolved", ratios=[])
            ratios.append(observed/gain)
        return dict(status="bounded", ratios=ratios)
