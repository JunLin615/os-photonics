"""Independent standard-library reader for a fixed source and detector."""
import json
import math
import sys


def shot_limit(k, alpha):
    """Largest mean with Pr(Poisson(mean) >= k) <= alpha, low-risk regime."""
    if type(k) is not int or not 1 <= k <= 100000 or not 1e-15 <= alpha <= .25:
        raise ValueError("unsupported electron threshold or per-frame risk")
    # Below k the upper tail terms decrease. Bound all remaining terms
    # by continuing with the largest remaining ratio. Avoid 1-CDF.
    constant = math.lgamma(k+1)
    def acceptable(mean):
        term = total = 1.
        j = k
        while True:
            ratio = mean/(j+1)
            remainder = term*ratio/(1-ratio)
            if remainder < total*1e-14:
                break
            term *= ratio
            total += term
            j += 1
        log_tail = k*math.log(mean)-mean-constant+math.log(total+remainder)
        return log_tail + 1e-8 <= math.log(alpha)
    low, high = 0., float(k)
    for _ in range(60):
        mid = (low+high)/2
        if acceptable(mid):
            low = mid
        else:
            high = mid
    return low


def exposure(signal, pump, options):
    """One sensing element, one signal frame and independent matched blanks."""
    n = options["blanks"]
    dark, read = options["dark_e_s"], options["read_rms_e"]
    goal, cap = options["target_snr"], options["mean_limit_e"]
    lo, hi = options["time_range_s"]
    if (not isinstance(options["source"], str) or not options["source"].strip()
            or type(n) is not int or n < 1 or not 0 < lo <= hi
            or not all(math.isfinite(v) and v >= 0 for v in [dark, read, goal, cap, lo, hi])
            or min(goal, cap) <= 0):
        raise ValueError("invalid exposure inputs")
    delivery = options["signal_delivery"]
    residual = options["pump_delivery"]
    if not all(math.isfinite(v) and 0 <= v <= 1 for v in (delivery, residual)):
        raise ValueError("invalid delivery fractions")
    s0, s1 = [x*delivery for x in signal]
    b = 1+1/n

    risk = options.get("clipping")
    budget = {}
    signal_cap = blank_cap = cap
    if risk is not None:
        k, alpha, share = risk["first_clip_e"], risk["max_probability"], risk["signal_share"]
        if not 0 < share < 1 or not 0 < alpha <= .25:
            raise ValueError("specify a risk split and joint clipping probability")
        signal_cap = min(cap, shot_limit(k, alpha*share))
        blank_cap = min(cap, shot_limit(k, alpha*(1-share)/n))
        budget["clipping"] = dict(first_clip_e=k, max_probability=alpha,
                                  signal_share=share, signal_mean_limit_e=signal_cap,
                                  blank_mean_limit_e=blank_cap, blanks=n)

    def bounds(x):
        # Lowest SNR at minimum signal and maximum background.
        # Highest charge at maximum signal and maximum background.
        rate = dark+x*pump[1]
        upper = min(hi, signal_cap/(s1+rate)) if s1+rate else hi
        if rate:
            upper = min(upper, blank_cap/rate)
        if not s0:
            return None, upper
        u = goal/s0
        v = u*(s0+b*rate)
        lower = max(lo, .5*u*(v+math.hypot(v, 2*math.sqrt(b)*read)))
        if not all(math.isfinite(k) for k in (lower, upper)):
            raise ValueError("unresolved count rate")
        return lower, upper

    def ok(x):
        lower, upper = bounds(x)
        return lower is not None and lower <= upper

    left, right = 0., 1.
    envelope = None
    if ok(0.):
        if ok(1.):
            left = 1.
        else:
            for _ in range(80):
                mid = (left+right)/2
                if ok(mid):
                    left = mid
                else:
                    right = mid
        envelope = [left, right]
    lower, upper = bounds(residual)
    return dict(source=options["source"], signal_e_s=[s0, s1],
                pump_e_s=[residual*r for r in pump], snr_min_time_s=lower,
                charge_max_time_s=upper, common_time_s=[lower, upper] if ok(residual) else None,
                largest_robust_pump_delivery=envelope, **budget)


def instrument(model, request):
    if model["schema"] != "os-photonics/receiver-envelope/1":
        raise ValueError("unknown envelope")
    a, b = request["scale_range"]
    if not 0 < a <= b < math.inf:
        raise ValueError("invalid common scale range")
    if request["signal_profile"] != model["signal_profile"]:
        raise ValueError("use the specified source shape and detector only")
    # Unknown angular or polarization channels retain the full passive range.
    def lookup(row, kind):
        if "angle_range_deg" in row:
            if "angle_deg" in row:
                raise ValueError("choose angle or interval")
            left, right = row["angle_range_deg"]
        else:
            left = right = row["angle_deg"]
        if not -90 < left <= right < 90:
            raise ValueError("invalid incidence")
        if kind == "pump":
            if not model["pump_nm"][0] <= row["wavelength_nm"] <= model["pump_nm"][1]:
                return None
        if "p_measure_fraction" in row:
            if kind != "signal" or "polarization" in row or "p_fraction" in row:
                raise ValueError("p_measure_fraction is a separate signal input")
            f, g = row["p_measure_fraction"]
            if not 0 <= f <= g <= 1:
                raise ValueError("invalid electron-weighted fraction")
            lo, hi = model["signal_scale"]
            if not lo <= a <= b <= hi:
                return None
            # Never apply the aggregate split separately in subranges.
            options = [cell for cell in model.get("signal_split", [])
                       if cell["angles"][0] <= left <= right <= cell["angles"][1]]
            if not options:
                return None
            lower, upper = 0., 1.
            for cell in options:
                for slope, floor, ceiling in cell["bounds"]:
                    if not all(map(math.isfinite, (slope, floor, ceiling))) or floor > ceiling:
                        raise ValueError("invalid spectral support")
                    lower = max(lower, floor+min(slope*f, slope*g))
                    upper = min(upper, ceiling+max(slope*f, slope*g))
            if lower > upper:
                raise ValueError("inconsistent split bounds")
            return lower, upper
        if "p_fraction" in row:
            if "polarization" in row:
                raise ValueError("choose polarization or p_fraction")
            f, g = row["p_fraction"]
            if not 0 <= f <= g <= 1:
                raise ValueError("expected ordered p power fractions in [0,1]")
            base = dict(row)
            del base["p_fraction"]
            if f == g == 0 or f == g == 1:
                return lookup(dict(base, polarization="p" if f else "s"), kind)
            s = lookup(dict(base, polarization="s"), kind)
            p = lookup(dict(base, polarization="p"), kind)
            if s is None or p is None:
                return None
            # Fixed source shape in both polarizations. The endpoint
            # mixtures bound every convex split, even across table seams.
            return (min((1-x)*s[0]+x*p[0] for x in (f, g)),
                    max((1-x)*s[1]+x*p[1] for x in (f, g)))
        pol = row["polarization"]
        if pol not in ("p", "s", "unknown"):
            raise ValueError("invalid local polarization")
        lo, hi = model[kind+"_scale"]
        if not lo <= a <= b <= hi:
            return None
        options = []
        for p in (("s", "p") if pol == "unknown" else (pol,)):
            rows = [r for r in model[kind] if r["polarization"] == p and
                    r["angles"][0] <= right and left <= r["angles"][1]]
            cuts = sorted({left, right} | {x for r in rows for x in r["angles"]
                                           if left < x < right})
            # Intersect all applicable bounds on each closed piece. Endpoints
            # can have extra constraints and cannot certify an interior gap.
            for l, h in list(zip(cuts, cuts[1:])) + [(x, x) for x in cuts]:
                covering = [r["T"] for r in rows if r["angles"][0] <= l
                            and h <= r["angles"][1]]
                if not covering:
                    return None
                lower = max(t[0] for t in covering)
                upper = min(t[1] for t in covering)
                if not 0 <= lower <= upper <= 1:
                    raise ValueError("inconsistent response")
                options.append((lower, upper))
        return min(r[0] for r in options), max(r[1] for r in options)

    def coefficients(row, lower):
        # Require a single bound valid over this whole angular support.
        # A row with a weaker lower bound cannot be credited at full value.
        if row.get("polarization") not in ("p", "s"):
            return None
        left, right = (row["angle_range_deg"] if "angle_range_deg" in row
                       else (row["angle_deg"], row["angle_deg"]))
        for cell in model["signal"]:
            if (cell["polarization"] == row["polarization"] and
                    cell["angles"][0] <= left <= right <= cell["angles"][1] and
                    cell["T"][0] == lower and "layer_coefficients" in cell):
                values = cell["layer_coefficients"]
                expected = len(model["layer_radius_nm"]) + int("substrate_thickness_nm" in model["stack"])
                if len(values) != expected or not all(map(math.isfinite, values)):
                    raise ValueError("invalid layer coefficients")
                return values
        return None

    same = request.get("common_signal_footprint", False)
    if type(same) is not bool:
        raise ValueError("supply a boolean footprint declaration")
    terms = []
    report = {}
    options = request.get('exposure')
    pump = [0., 0.]
    for kind in ("pump", "signal"):
        low = high = total = missing = 0.
        for r in request[kind]:
            power = r["power_W"]
            if not math.isfinite(power) or power <= 0:
                raise ValueError("expected positive watts")
            interval = lookup(r, kind)
            if interval is None:
                missing += power
                interval = (0, 1)
            elif kind == "signal" and same:
                vector = coefficients(r, interval[0])
                if vector is not None:
                    terms.append((power, vector))
            if options is not None and kind == "pump":
                qe, w = r["qe_e_per_photon"], r["wavelength_nm"]
                if not (0 <= qe <= 1 and 0 < w < math.inf):
                    raise ValueError("supply calibrated pump yield and wavelength")
                rate = power*qe*w*1e-9/(6.62607015e-34*299792458)
                for j in (0, 1):
                    pump[j] += rate*interval[j]
            total += power
            low += interval[0]*power
            high += interval[1]*power
        if not 0 < total < math.inf:
            raise ValueError("supply both bands")
        if kind == "signal" and same:
            cancel = 0.
            if terms:
                for j in range(len(terms[0][1])):
                    values = [(power/total)*v[j] for power, v in terms]
                    cancel += math.fsum(map(abs, values))-abs(math.fsum(values))
            gain = max(0., cancel-1e-11)
            low += total*gain
            if not math.isfinite(low) or low > high:
                raise ValueError("inconsistent common footprint")
        report[kind] = dict(incident_W=total, uncovered_W=missing, fraction=[low/total, high/total])
        if kind == "pump":
            report[kind]["leak_W"] = [low, high]
        else:
            if same:
                report[kind].update(channel_gain=gain, supported_rows=len(terms))
            report[kind]["detected_e_s"] = [x*model["unfiltered_e_s_per_W"] for x in (low, high)]
    if options is not None:
        signal = report["signal"]["detected_e_s"]
        if not all(math.isfinite(x) and x >= 0 for x in signal+pump):
            raise ValueError("invalid electron rate")
        report["exposure"] = exposure(signal, pump, options)
    return report


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as f:
        print(json.dumps(instrument(json.load(f), json.load(sys.stdin)), allow_nan=False))
