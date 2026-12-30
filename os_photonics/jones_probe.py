"""Equal-total-intensity tomography of one Hermitian Jones response."""
from fractions import Fraction
from itertools import combinations
from math import isfinite, isqrt, nextafter


def states(*, squared_norm):
    """Rows x+, y+, x−, y−, then each pair in phase and in quadrature."""
    import numpy as np
    if not 0 < squared_norm < np.inf:
        raise ValueError("expected positive finite squared norm")
    basis = np.eye(4)
    pairs = [(basis[i]+phase*basis[j])*np.sqrt(squared_norm/2)
             for i, j in combinations(range(4), 2) for phase in (1, 1j)]
    return np.vstack([basis*np.sqrt(squared_norm), pairs])


def recover(*, squared_norm, readings, errors, repeat=None):
    """Return matrix and a row-sum operator error including coefficient rounding."""
    import numpy as np
    if (len(readings) != 16 or len(errors) != 16 or not 0 < squared_norm < np.inf
            or not all(isfinite(v) for v in readings) or not all(0 <= e < np.inf for e in errors)):
        raise ValueError("expected 16 readings and hard errors at positive norm")
    power = Fraction(squared_norm)
    y = [Fraction(v)/power for v in readings]
    e = [Fraction(v)/power for v in errors]
    bias = radius = Fraction(0)
    if repeat is not None:
        ratio, value, error = map(Fraction, repeat)
        if not 0 <= ratio < 1 or error < 0:
            raise ValueError("expected [power ratio below one, reading, absolute error]")
        bias = (value-ratio*Fraction(readings[0]))/(1-ratio)
        radius = (error+ratio*Fraction(errors[0]))/(1-ratio)
    matrix = np.zeros((4, 4), complex)
    budget = [Fraction(0)]*4
    for i in range(4):
        # Shared bias shifts the diagonal only. Paired differences
        # cancel it before any floating-point rounding.
        diagonal = y[i]-bias/power
        matrix[i, i] = float(diagonal)
        budget[i] = e[i]+radius/power+abs(Fraction(matrix[i, i].real)-diagonal)
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        r = 4+2*k
        mean = (y[i]+y[j])/2
        real, imag = y[r]-mean, mean-y[r+1]
        matrix[i, j] = complex(real, imag)
        matrix[j, i] = matrix[i, j].conjugate()
        # Use |Re|+|Im| to avoid rounding down a modulus.
        width = (e[r]+e[r+1]+e[i]+e[j]
                 +abs(Fraction(matrix[i, j].real)-real)+abs(Fraction(matrix[i, j].imag)-imag))
        budget[i] += width
        budget[j] += width
    peak = max(budget)
    limit = float(peak)
    if Fraction(limit) < peak:
        limit = nextafter(limit, float("inf"))
    if not isfinite(limit):
        raise ArithmeticError("nonfinite operator budget")
    result = dict(matrix=matrix, operator_error=limit)
    if repeat is not None:
        result["bias_interval"] = [str(bias-radius), str(bias+radius)]
    return result


def timed(*, squared_norm, readings, errors, times_s, power_ratio, anchors, curvature=0,
          shared=False):
    """Bound departure from affine additive drift via two repeat measurements of probe zero.

    anchors contains two [time_s, reading, absolute_error] triples acquired
    at the same known power_ratio relative to the sixteen main probes.
    """
    if len(times_s) != 16 or len(readings) != 16 or len(errors) != 16:
        raise ValueError("expected 16 timed readings and errors")
    (start, left, low), (end, right, high) = [tuple(map(Fraction, row)) for row in anchors]
    times = [Fraction(t)-start for t in times_s]
    duration = end-start
    ratio = Fraction(power_ratio)
    if (duration <= 0 or not 0 <= ratio < 1 or min(low, high, *errors) < 0
            or min(times) < 0 or max(times) > duration):
        raise ValueError("invalid anchor interval, ratio or error")
    curvature = Fraction(curvature)
    if curvature < 0:
        raise ValueError("expected nonnegative absolute curvature bound")

    def remainder(t):
        return curvature*t*(duration-t)/2

    slope = (right-left)/duration
    initial = (left-ratio*(Fraction(readings[0])-times[0]*slope))/(1-ratio)
    corrected, uncertainty = [], []
    for t, y, e in zip(times, readings, errors):
        corrected.append(Fraction(y)-initial-t*slope)
        # Collect coefficients of the same noisy input before taking
        # absolute values. The first reading is reused in every estimate.
        c = (t+ratio*times[0]/(1-ratio))/duration
        uncertainty.append(Fraction(e)+ratio*Fraction(errors[0])/(1-ratio)
                           +abs(1/(1-ratio)-c)*low+abs(c)*high
                           +remainder(t)+ratio*remainder(times[0])/(1-ratio))
    result = recover(squared_norm=squared_norm, readings=corrected, errors=uncertainty)
    result.update(initial=str(initial), slope_per_s=str(slope), slope_error_per_s=str((low+high)/duration))
    if type(shared) is not bool:
        raise ValueError("expected a boolean shared switch")
    if shared:
        return _shared(result, power=Fraction(squared_norm), times=times, errors=errors,
                       ratio=ratio, knots=[0, duration], widths=[low, high],
                       corrected=corrected, curvature=curvature)
    return result


def pilot(*, anchors, reading):
    """Test an independent repeat against linear interpolation of two anchors."""
    (a, x, u), (b, y, v) = [tuple(map(Fraction, row)) for row in anchors]
    t, z, e = map(Fraction, reading)
    if not a < t < b or min(u, v, e) < 0:
        raise ValueError("expected an interior pilot and nonnegative errors")
    p = (t-a)/(b-a)
    residual = z-((1-p)*x+p*y)
    error = e+(1-p)*u+p*v
    lower = 2*max(Fraction(0), abs(residual)-error)/((t-a)*(b-t))
    return dict(status="incompatible" if lower else "unresolved",
                residual=str(residual), error=str(error), curvature_lower=str(lower))


def _peano(times, weights):
    """Integral of |sum_i weights_i (times_i-s)_+| for affine annihilators."""
    if sum(weights) or sum(t*w for t, w in zip(times, weights)):
        raise ValueError("weights must annihilate affine functions")
    # Sweep from the right. On each open interval the slope is
    # minus the sum of the weights of all knots to its right.
    jumps = {}
    for t, w in zip(times, weights):
        jumps[t] = jumps.get(t, 0)+w
    knots = sorted(jumps, reverse=True)
    total = b = slope = Fraction(0)
    for u, t in zip(knots, knots[1:]):
        slope += jumps[u]
        a = b+slope*(u-t)
        size = abs(a)+abs(b)
        if a*b < 0:
            size = Fraction(a*a+b*b)/size
        total += Fraction(u-t)*size/2
        b = a
    return total


def _shared(result, *, power, times, errors, ratio, knots, widths,
            corrected, curvature, inputs=(), coherence=(1, 0), coherence_radius=0, arm_amplitudes=None):
    """Propagate each matrix entry directly from the original timed readings."""
    matrix = result["matrix"]
    spans = [_span(knots, t) for t in times]
    limits = [*map(Fraction, errors), *widths]

    def bound(row, value):
        # All rows use the first full-power reading to estimate the
        # common pilot level. Nearby observations share local anchors.
        gains = [Fraction(row.get(i, 0))/power for i in range(16)]
        exact = sum(w*v for w, v in zip(gains, corrected))
        gains[0] += sum(gains)*ratio/(1-ratio)
        anchor = [Fraction(0)]*len(knots)
        for g, (j, p) in zip(gains, spans):
            anchor[j] -= g*(1-p)
            anchor[j+1] -= g*p
        weights = gains+anchor
        noise = sum(abs(w)*e for w, e in zip(weights, limits))
        return noise+curvature*_peano(times+knots, weights)+abs(Fraction(value)-exact)

    sums = [bound({i: 1}, matrix[i, i].real) for i in range(4)]
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        real = bound({4+2*k: 1, i: -.5, j: -.5}, matrix[i, j].real)
        imag = bound({5+2*k: -1, i: .5, j: .5}, matrix[i, j].imag)
        sums[i] += real+imag
        sums[j] += real+imag
    peak = max(sums)
    limit = float(peak)
    if Fraction(limit) < peak:
        limit = nextafter(limit, float("inf"))
    if not isfinite(limit):
        raise ArithmeticError("nonfinite shared error budget")
    report = dict(result, separate_error=result["operator_error"], operator_error=limit)
    def coefficient(weights):
        exact = sum(weights[i]*corrected[i] for i in weights)/power
        return exact, bound(weights, exact)

    estimates = []
    for low, high in _query_bounds(coefficient, inputs, coherence, coherence_radius, arm_amplitudes):
        estimate = float((low+high)/2)
        error = max(Fraction(estimate)-low, high-Fraction(estimate))
        width = float(error)
        if Fraction(width) < error:
            width = nextafter(width, float("inf"))
        if not isfinite(width):
            raise ArithmeticError("nonfinite functional budget")
        estimates.append(dict(value=estimate, error=width))
    if estimates:
        report["predictions"] = estimates
    return report


def _query_bounds(coefficient, inputs, coherence, coherence_radius, arm_amplitudes):
    """Rational endpoints from a probe-weight to center/budget map."""
    radius = Fraction(coherence_radius)
    coherence = tuple(map(Fraction, coherence))
    u, s = coherence
    if not 0 <= radius <= 1 or u*u+s*s > (1-radius)**2:
        raise ValueError("coherence disk must lie inside the closed unit disk")
    box = _amplitude_box(arm_amplitudes) if arm_amplitudes is not None else None

    for v in inputs:
        row = _functional(v, coherence)
        disk_error = Fraction(0)
        if radius:
            # The true linear response to mean coherence has two
            # uncertain slopes. Bound each directly from all probes.
            base = _functional(v, (0, 0))
            slopes = []
            for direction in ((1, 0), (0, 1)):
                unit = _functional(v, direction)
                diff = {i: unit[i]-base[i] for i in base}
                exact, budget = coefficient(diff)
                slopes.append(abs(exact)+budget)
            disk_error = radius*_norm_upper(*slopes)
        if box is None:
            value, error = coefficient(row)
            yield value-error-disk_error, value+error+disk_error
        else:
            # The cross coefficient includes the unknown coherence.
            # Products are nonnegative, so the lower and upper
            # coefficient bounds apply everywhere on the rectangle.
            left = _functional([*v[:2], 0, 0])
            right = _functional([0, 0, *v[2:]])
            cross = {i: row[i]-left[i]-right[i] for i in row}
            a, ea = coefficient(left)
            b, eb = coefficient(right)
            c, ec = coefficient(cross)
            ec += disk_error
            low = _quad_min(a-ea, b-eb, c-ec, *box)
            high = -_quad_min(-a-ea, -b-eb, -c-ec, *box)
            yield low, high


def _quad_min(aa, bb, ab, x, y):
    """Minimum of aa*x²+bb*y²+ab*x*y on a closed rectangle."""
    # Any interior stationary point lies on a stationary ray reaching
    # an edge because the polynomial is homogeneous.
    points = [(u, v) for u in x for v in y]
    if aa > 0:
        for v in y:
            u = -ab*v/(2*aa)
            if x[0] <= u <= x[1]:
                points.append((u, v))
    if bb > 0:
        for u in x:
            v = -ab*u/(2*bb)
            if y[0] <= v <= y[1]:
                points.append((u, v))
    return min(aa*u*u+bb*v*v+ab*u*v for u, v in points)


def _amplitude_box(bounds):
    x, y = bounds

    def arm(interval):
        low, high = map(Fraction, interval)
        if low < 0 or high < low:
            raise ValueError("expected ordered nonnegative field multipliers")
        return low, high

    return arm(x), arm(y)


def _norm_upper(x, y):
    """Round the Euclidean norm of two fractions upwards."""
    square = x*x+y*y
    scaled = (square.numerator*square.denominator) << 128
    root = isqrt(scaled)
    return Fraction(root+(root*root < scaled), square.denominator << 64)


def _functional(v, coherence=(1, 0)):
    """Real coefficients mapping the calibration readings to vᴴ M v."""
    if len(v) != 4:
        raise ValueError("expected two xy Jones pairs")
    u, s = map(Fraction, coherence)
    if u*u+s*s > 1:
        raise ValueError("coherence must be inside the closed unit disk")
    components = [(Fraction(z.real), Fraction(z.imag)) for z in map(complex, v)]
    row = {i: x*x+y*y for i, (x, y) in enumerate(components)}
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        x, y = components[i]
        a, b = components[j]
        # The quadrature calibration reading contains -Im M_ij.
        real, imag = x*a+y*b, x*b-y*a
        if i < 2 <= j:
            real, imag = u*real-s*imag, u*imag+s*real
        row[4+2*k], row[5+2*k] = 2*real, 2*imag
        row[i] -= real+imag
        row[j] -= real+imag
    return row


def _span(knots, t):
    from bisect import bisect_right
    if not knots[0] <= t <= knots[-1]:
        raise ValueError("probe time outside anchor coverage")
    j = min(len(knots)-2, bisect_right(knots, t)-1)
    return j, (t-knots[j])/(knots[j+1]-knots[j])


def _deltas(readings, errors, times_s, power_ratio, anchors, curvature):
    if len(times_s) != 16 or len(readings) != 16 or len(errors) != 16 or len(anchors) < 2:
        raise ValueError("expected 16 timed readings and at least two anchors")
    knots, values, widths = [list(map(Fraction, col)) for col in zip(*anchors)]
    times = list(map(Fraction, times_s))
    ratio, bound = Fraction(power_ratio), Fraction(curvature)
    if (any(b <= a for a, b in zip(knots, knots[1:])) or not 0 <= ratio < 1
            or min(bound, *widths, *errors) < 0 or any(len(a) != 3 for a in anchors)):
        raise ValueError("invalid anchor order, ratio or error")
    delta, limits = [], []
    for t, y, e in zip(times, readings, errors):
        j, p = _span(knots, t)
        delta.append(Fraction(y)-(1-p)*values[j]-p*values[j+1])
        limits.append(Fraction(e)+(1-p)*widths[j]+p*widths[j+1]
                      +bound*(t-knots[j])*(knots[j+1]-t)/2)
    return knots, widths, times, ratio, bound, delta, limits


def gain_intervals(*, squared_norm, readings, errors, times_s, power_ratio,
                   anchors, curvature, gains, anchor_gains, gain_offset=(0, 0), all_pairs=False,
                   first_background=None, first_slope=None):
    """Recover a matrix with per-exposure positive signal gain intervals.

    Each gain multiplies only the optical term. Each anchor has an
    additional known power_ratio relative to ideal probe zero.
    A list or tuple specifies one ratio per anchor.
    One common gain_offset is added to every specified gain.
    all_pairs intersects necessary bounds from all bracketing anchors.
    first_background bounds additive drift at the first full-power probe.
    first_slope bounds its time derivative there in reading units per second.
    """
    if isinstance(power_ratio, (list, tuple)):
        ratios = list(map(Fraction, power_ratio))
    else:
        ratios = [Fraction(power_ratio)]*len(anchors)
    if len(ratios) != len(anchors) or any(not 0 <= r < 1 for r in ratios):
        raise ValueError("expected one relative power in [0, 1) per anchor")
    knots, widths, times, _, curvature, delta, limits = _deltas(
        readings, errors, times_s, 0, anchors, curvature)
    if len(gains) != 16 or len(anchor_gains) != len(knots) or not 0 < squared_norm < float("inf"):
        raise ValueError("expected positive finite norm and one gain pair per exposure")

    low, high = map(Fraction, gain_offset)
    if low > high:
        raise ValueError("expected ordered common gain offset")

    def positive(pair):
        a, b = map(Fraction, pair)
        if a+low <= 0 or a > b:
            raise ValueError("expected ordered positive gains")
        return a, b

    def hull(values):
        values = list(values)
        return min(values), max(values)

    probes = list(map(positive, gains))
    pilots = list(map(positive, anchor_gains))
    if type(all_pairs) is not bool:
        raise ValueError("all_pairs must be boolean")

    def equations(i):
        t = times[i]
        local, _ = _span(knots, t)
        nearby = local, local+1
        pairs = combinations(range(len(knots)), 2) if all_pairs else [nearby]
        for j, k in pairs:
            if not knots[j] <= t <= knots[k]:
                continue
            p = (t-knots[j])/(knots[k]-knots[j])
            left, right = (1-p)*ratios[j], p*ratios[k]
            weights = [left*a+right*b for a, b in zip(pilots[j], pilots[k])]
            if (j, k) == nearby:
                d, e = delta[i], limits[i]
            else:
                d = Fraction(readings[i])-(1-p)*Fraction(anchors[j][1])-p*Fraction(anchors[k][1])
                e = (Fraction(errors[i])+(1-p)*widths[j]+p*widths[k]
                     +curvature*(t-knots[j])*(knots[k]-t)/2)
            yield (d-e, d+e), weights, left+right, (j, k) == nearby

    def intersect(bounds):
        return max(a for a, _ in bounds), min(b for _, b in bounds)

    info, candidates = {}, []
    for differences, weights, common, local in equations(0):
        denominator = [probes[0][0]-weights[1]+(1-common)*low,
                       probes[0][1]-weights[0]+(1-common)*high]
        if local:
            info["denominator"] = list(map(str, denominator))
        if not denominator[0] <= 0 <= denominator[1]:
            candidates.append(hull(d/g for d in differences for g in denominator))
    if all_pairs:
        info["usable_pairs"] = len(candidates)
    if first_slope is not None and first_background is None:
        raise ValueError("a slope requires a first background interval")
    if first_background is not None:
        dark_low, dark_high = map(Fraction, first_background)
        if dark_low > dark_high:
            raise ValueError("expected ordered background interval")
        y, e = Fraction(readings[0]), Fraction(errors[0])
        candidates.append(hull(d/g for d in (y-e-dark_high, y+e-dark_low)
                               for g in (probes[0][0]+low, probes[0][1]+high)))
    if first_slope is not None:
        start, stop = map(Fraction, first_slope)
        if start > stop:
            raise ValueError("expected ordered background derivative interval")

        def signal(t, reading, error):
            dt = t-times[0]
            slopes = (dt*start, dt*stop)
            width = Fraction(error)+curvature*dt*dt/2
            return (Fraction(reading)-dark_high-max(slopes)-width,
                    Fraction(reading)-dark_low-min(slopes)+width)

        for j, (t, ratio) in enumerate(zip(knots, ratios)):
            bounds = signal(t, anchors[j][1], widths[j])
            if ratio:
                candidates.append(hull(d/(ratio*g) for d in bounds
                                       for g in (pilots[j][0]+low, pilots[j][1]+high)))
            elif not bounds[0] <= 0 <= bounds[1]:
                return dict(info, status="incompatible", anchor=j)
    if not candidates:
        return dict(info, status="unresolved")
    zero = intersect(candidates)
    intervals = [zero]
    for i in range(1, 16):
        # For fixed probe zero this ratio is linear fractional in
        # the common offset with positive denominator throughout.
        candidates = []
        for differences, weights, common, _ in equations(i):
            candidates.append(hull((d+(w+common*c)*z)/(g+c)
                                   for d in differences for w in weights
                                   for z in zero for g in probes[i] for c in {low, high}))
        if first_slope is not None:
            bounds = signal(times[i], readings[i], errors[i])
            candidates.append(hull(d/g for d in bounds
                                   for g in (probes[i][0]+low, probes[i][1]+high)))
        intervals.append(intersect(candidates))
    for i, (a, b) in enumerate(intervals):
        if a > b:
            return dict(info, status="incompatible", probe=i, gap=str(a-b))
    result = recover(squared_norm=squared_norm, readings=[(a+b)/2 for a, b in intervals],
                     errors=[(b-a)/2 for a, b in intervals])
    return dict(info, status="bounded", intervals=[[str(a), str(b)] for a, b in intervals], **result)


def segmented(*, squared_norm, readings, errors, times_s, power_ratio, anchors, curvature,
              inputs=(), coherence=(1, 0), coherence_radius=0, arm_amplitudes=None):
    """Interpolate repeated lower-power probes on consecutive time intervals."""
    knots, widths, times, ratio, bound, delta, limits = _deltas(
        readings, errors, times_s, power_ratio, anchors, curvature)
    corrected = [d+delta[0]*ratio/(1-ratio) for d in delta]
    uncertainty = [u+limits[0]*ratio/(1-ratio) for u in limits]
    result = recover(squared_norm=squared_norm, readings=corrected, errors=uncertainty)
    return _shared(result, power=Fraction(squared_norm), times=times, errors=errors,
                   ratio=ratio, knots=knots, widths=widths, corrected=corrected, curvature=bound,
                   inputs=inputs, coherence=coherence, coherence_radius=coherence_radius,
                   arm_amplitudes=arm_amplitudes)


def shutter_errors(*, times_s, widths_s, errors, curvature):
    """Inflate non-overlapping rectangular gate errors for use at gate centers.

    A fixed optical state and additive bias with bounded absolute second
    derivative are required throughout each complete exposure.
    """
    if not len(times_s) == len(widths_s) == len(errors) or not len(times_s):
        raise ValueError("expected matching center times, widths and hard errors")
    bound = Fraction(curvature)
    if bound < 0:
        raise ValueError("expected nonnegative curvature")
    gates, adjusted = [], []
    for t, d, error in zip(times_s, widths_s, errors):
        t, d, error = map(Fraction, (t, d, error))
        if d <= 0 or error < 0:
            raise ValueError("expected positive duration and nonnegative error")
        gates.append((t-d/2, t+d/2))
        adjusted.append(error+bound*d*d/24)
    previous = None
    for lo, hi in sorted(gates):
        if previous is not None and lo < previous:
            raise ValueError("overlapping exposures")
        previous = hi
    return adjusted


def gain_predictions(*, inputs, gains, anchor_gains, gain_offset=(0, 0),
                     coherence=(1, 0), coherence_radius=0, arm_amplitudes=None, **settings):
    """Query intervals after factoring out a shared positive gain.

    Uses gain_intervals settings. The offset c must satisfy 1+c > 0.
    The returned denominator is for the normalized system.
    """
    low, high = map(Fraction, gain_offset)
    if low <= -1 or high < low:
        raise ValueError("expected ordered offset with positive common factor")
    factors = (1+low, 1+high)

    def normalize(pair):
        a, b = map(Fraction, pair)
        if b < a:
            raise ValueError("expected ordered gains")
        values = [1+(g-1)/f for g in (a, b) for f in factors]
        return min(values), max(values)

    normalized = gain_intervals(**settings, gains=list(map(normalize, gains)),
                                anchor_gains=list(map(normalize, anchor_gains)))
    info = dict(status=normalized["status"], denominator=normalized["denominator"])
    if normalized["status"] != "bounded":
        return normalized
    intervals = [tuple(map(Fraction, pair)) for pair in normalized["intervals"]]
    scale = Fraction(settings["squared_norm"])

    def coefficient(row):
        # Combine before undoing the common multiplier, preserving
        # cancellation between opposite signs of probe weights.
        pairs = [(w*intervals[i][0], w*intervals[i][1]) for i, w in row.items()]
        a, b = sum(map(min, pairs))/scale, sum(map(max, pairs))/scale
        return (a+b)/2, (b-a)/2

    predictions = []
    for ends in _query_bounds(coefficient, inputs, coherence, coherence_radius, arm_amplitudes):
        values = [x/f for x in ends for f in factors]
        predictions.append([str(min(values)), str(max(values))])
    return dict(info, predictions=predictions)


def gain_witness(*, readings, anchor_readings, power_ratio, gain_radius, squared_norm,
                 first, product, inputs=()):
    """Exact single-observable witness with a free constant additive offset.

    Assumes ideal probe states, common relative anchor power and
    independent per-exposure gain intervals centered at unity.
    No restrictions from a device model or other channels are imposed.
    """
    f, q, r, radius, power = map(Fraction, (first, product, power_ratio, gain_radius, squared_norm))
    y, z = list(map(Fraction, readings)), list(map(Fraction, anchor_readings))
    if len(y) != 16 or not z or not f or not 0 < r < 1 or not 0 <= radius < 1 or power <= 0:
        raise ValueError("expected 16 probes, anchors, nonzero first signal and valid scales")
    bias = -q*f
    gain = q+y[0]/f
    anchors = [(q+v/f)/r for v in z]
    if any(abs(g-1) > radius for g in [gain, *anchors]):
        return dict(status="unresolved")
    ideal = [(v-bias)/gain for v in y]
    assert ideal[0] == f
    assert all(gain*v+bias == a for v, a in zip(ideal, y))
    assert all(g*r*f+bias == a for g, a in zip(anchors, z))

    # For H or -H bound each off-diagonal magnitude by |Re|+|Im|.
    sign = 1 if f > 0 else -1
    margins = [sign*v for v in ideal[:4]]
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        mean = (ideal[i]+ideal[j])/2
        size = abs(ideal[4+2*k]-mean)+abs(mean-ideal[5+2*k])
        margins[i] -= size
        margins[j] -= size
    values = [sum(ideal[i]*w for i, w in _functional(v).items())/power for v in inputs]
    return dict(status="witness", signal=list(map(str, ideal)), gain=str(gain),
                anchor_gains=list(map(str, anchors)), bias=str(bias),
                signed_lower=str(min(margins)/power), predictions=list(map(str, values)))


def nonnegative_response(*, signals):
    """Exact PSD check of a Hermitian response from 16 ideal equal-power probes.

    The common positive normalization does not affect the result.
    """
    y = list(map(Fraction, signals))
    if len(y) != 16:
        raise ValueError("expected sixteen ideal signals")
    # Realification [[A, -B], [B, A]] of A+iB, ordered real then imaginary.
    a = [[Fraction(0)]*8 for _ in range(8)]
    for i in range(4):
        a[i][i] = a[i+4][i+4] = y[i]
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        mean = (y[i]+y[j])/2
        real, imag = y[4+2*k]-mean, mean-y[5+2*k]
        a[i][j] = a[j][i] = a[i+4][j+4] = a[j+4][i+4] = real
        a[i+4][j] = a[j][i+4] = imag
        a[i][j+4] = a[j+4][i] = -imag
    for i in range(8):
        pivot = a[i][i]
        if pivot < 0 or (not pivot and any(a[i][i+1:])):
            return False
        if pivot:
            for j in range(i+1, 8):
                for k in range(i+1, 8):
                    a[j][k] -= a[j][i]*a[i][k]/pivot
    return True


def positive_lower(*, intervals, squared_norm, vector, steps=4, tie="midpoint", joint=False):
    """Lower bound a nonnegative Hermitian response using exact supporting cuts.

    intervals enclose ideal probe signals in states() order. A positive
    semidefinite response is assumed. The numerical eigensolver only
    suggests directions. Each cut uses the exact represented vector.
    """
    import numpy as np
    power = Fraction(squared_norm)
    pairs = [tuple(map(Fraction, pair)) for pair in intervals]
    if (len(pairs) != 16 or any(lo > hi for lo, hi in pairs) or power <= 0
            or type(steps) is not int or steps < 0):
        raise ValueError("expected sixteen ordered intervals, positive norm and nonnegative steps")

    if tie not in ("midpoint", "lower"):
        raise ValueError("unknown zero-weight selection")

    def support(row):
        return sum(min(row[i]*a, row[i]*b) for i, (a, b) in enumerate(pairs))/power

    row = _functional(vector)
    if type(joint) is not bool:
        raise ValueError("joint must be boolean")
    if joint:
        return _joint_lower(row, pairs, support, steps)
    value = support(row)
    history = [str(max(Fraction(0), value))]
    cuts = []
    for _ in range(steps):
        corner = [(a+b)/2 if not row[i] and tie == "midpoint" else a if row[i] >= 0 else b
                  for i, (a, b) in enumerate(pairs)]
        matrix = recover(squared_norm=power, readings=corner, errors=[0]*16)["matrix"]
        v = np.linalg.eigh(matrix)[1][:, 0]
        direction = _functional(v)
        witness = [[float(z.real), float(z.imag)] for z in v]
        # If even the largest possible response is negative, PSD is impossible.
        gap = support({i: -d for i, d in direction.items()})
        if gap > 0:
            return dict(status="incompatible", gap=str(gap), direction=witness)
        # min_y (row - t*direction)·y is piecewise linear. Endpoints
        # of positive segments are the only candidates needed for t>=0.
        best, weight = value, Fraction(0)
        for i, d in direction.items():
            if d and row[i]*d > 0:
                t = row[i]/d
                candidate = support({j: row[j]-t*direction[j] for j in row})
                if candidate > best:
                    best, weight = candidate, t
        if not weight:
            break
        row = {j: row[j]-weight*direction[j] for j in row}
        value = best
        cuts.append(dict(direction=witness, weight=str(weight)))
        history.append(str(max(Fraction(0), value)))
    return dict(status="bounded", lower=history[-1], history=history, cuts=cuts)


def _joint_lower(row, pairs, support, steps):
    """Optimize several cuts numerically, certify each bound independently."""
    import numpy as np
    from scipy.optimize import linprog

    scale = max(abs(x) for pair in pairs for x in pair) or Fraction(1)
    bounds = [[float(x/scale) for x in pair] for pair in pairs]
    objective = [float(row[i]) for i in range(16)]
    corner = [lo if c >= 0 else hi for (lo, hi), c in zip(bounds, objective)]
    history = [str(max(Fraction(0), support(row)))]
    directions, witnesses, cuts = [], [], []
    reason = "step_limit"
    for _ in range(steps):
        matrix = recover(squared_norm=1, readings=corner, errors=[0]*16)["matrix"]
        eig, vectors = np.linalg.eigh(matrix)
        if eig[0] >= 0:
            reason = "no_negative_eigenvalue"
            break
        v = vectors[:, 0]
        directions.append(_functional(v))
        witnesses.append([[float(z.real), float(z.imag)] for z in v])
        gap = support({i: -d for i, d in directions[-1].items()})
        if gap > 0:
            return dict(status="incompatible", gap=str(gap), direction=witnesses[-1])
        # The primal and marginals are proposals only. Any nonnegative
        # weights on these directions yield a valid lower bound.
        constraints = [[-float(w[i]) for i in range(16)] for w in directions]
        fit = linprog(objective, A_ub=constraints, b_ub=np.zeros(len(directions)), bounds=bounds)
        if (not fit.success or not np.isfinite(fit.x).all()
                or not np.isfinite(fit.ineqlin.marginals).all()):
            reason = "lp_unresolved"
            break
        corner = fit.x
        weights = [Fraction(max(0., -x)) for x in fit.ineqlin.marginals]
        trial = {i: row[i]-sum(t*d[i] for t, d in zip(weights, directions)) for i in row}
        value = support(trial)
        previous = Fraction(history[-1])
        if value > previous:
            cuts = [dict(direction=w, weight=str(t)) for w, t in zip(witnesses, weights) if t]
        history.append(str(max(value, previous)))
    return dict(status="bounded", lower=history[-1], history=history, cuts=cuts, stop=reason)
