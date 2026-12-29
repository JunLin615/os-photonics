"""Synthetic two-sector cylinder experiment. All net readings in nW."""
import json
from math import acos, cos, pi, radians, sin, sqrt
from itertools import product

from os_photonics import solve


def predict(candidates):
    # Width in nm maps to nW here because irradiance times length is 1 W/m.
    requests = []
    for radius, gap in candidates:
        for inner, outer in [(0, 1), (1, 1.4)]:
            requests.append(dict(task="subcylinder", wavelength_nm=532,
                                 radius_nm=radius, gap_nm=gap, n=[1.5, .02],
                                 substrate_n=1.5, collection=dict(
                                     inner_na=inner, na=outer, stokes=[1, 0, 1, 0],
                                     irradiance_W_m2=1000, length_y_m=.001)))
    rows = [item["result"]["collection"] for item in solve(requests)]
    for geom, low, high in zip(candidates, rows[::2], rows[1::2]):
        if low["status"] != "computed" or high["status"] != "computed":
            raise ValueError(f"unresolved channel at {geom}")
        intensity, q, u, v = high["stokes_nm"]
        assert abs(high["power_W"]*1e9 - intensity) < 1e-10
        yield geom, (low["power_W"]*1e9, intensity, (intensity+q)/2, (intensity-q)/2, q, u, v)


def compatible(models, observed, relative, leakage):
    """Eliminate a single common irradiance scale and bounded s leakage."""
    out = []
    for (radius, gap), (low, high, p, s, *_) in models:
        lower, upper = .4, 2.5
        for value, minimum, maximum in zip(observed, (low, high, p),
                                          (low, high, p+leakage*s)):
            assert 0 < minimum <= maximum
            lower = max(lower, value*(1-relative)/maximum)
            upper = min(upper, value*(1+relative)/minimum)
        if lower <= upper:
            out.append(dict(radius_nm=radius, gap_nm=gap,
                            irradiance_W_m2=[1000*lower, 1000*upper]))
    return out


def ratio_extrema(base, candidate):
    """Exact analyzer-power ratio extrema for positive definite Stokes data."""
    def form(a, b):
        return a[0]*b[0] - sum(u*v for u, v in zip(a[1:], b[1:]))

    def stokes(row):
        _, intensity, _, _, q, u, v = row
        return intensity, q, u, v

    a, b = stokes(base), stokes(candidate)
    aa, ab, bb = form(a, a), form(a, b), form(b, b)
    assert aa > 0 and bb > 0
    delta = sqrt(ab*ab-aa*bb)
    low, high = bb/(ab+delta), (ab+delta)/aa
    # Independently check the supporting analyzer directions.
    for r in (low, high):
        v = [y-r*x for x, y in zip(a, b)]
        axis = [-z/v[0] for z in v[1:]]
        assert abs(sum(z*z for z in axis)-1) < 1e-10
        def transmitted(s):
            return .5*(s[0]+sum(u*z for u, z in zip(axis, s[1:])))
        assert abs(transmitted(b)/transmitted(a)-r) < 1e-10
    return low, high


def design(models, surviving, leakage, cap_deg, relative, floor_nW=0.):
    """Maximize minimum separation of possible readings on a 3 degree grid."""
    feasible = []
    for item in surviving:
        key = (item["radius_nm"], item["gap_nm"])
        _, intensity, _, _, q, u, v = dict(models)[key]
        norm = sqrt(q*q + u*u + v*v)
        feasible.append((key, item["irradiance_W_m2"], intensity, (q, u, v), norm))

    def project(axis):
        bounds = []
        for key, (lo, hi), intensity, vector, norm in feasible:
            cosine = sum(x*y for x, y in zip(axis, vector))/norm if norm else 0
            d = acos(max(-1., min(1., cosine)))
            low = norm*cos(min(pi, d+radians(cap_deg)))
            high = norm*cos(max(0., d-radians(cap_deg)))
            # Leakage multiplies the orthogonal analyzer power.
            pmin = lo/2000*(intensity+low)
            pmax = hi/2000*((1+leakage)*intensity+(1-leakage)*high)
            bounds.append((max(0., (pmin-floor_nW)/(1+relative)),
                           (pmax+floor_nW)/(1-relative), key))
        bounds.sort()
        gap = min(b[0]-a[1] for a, b in zip(bounds, bounds[1:]))
        return gap, bounds

    best = linear = None
    for az in range(0, 360, 3):
        for el in range(-90, 91, 3):
            a, e = radians(az), radians(el)
            axis = cos(a)*cos(e), sin(a)*cos(e), sin(e)
            gap, bounds = project(axis)
            if best is None or gap > best["gap_nW"]:
                best = dict(gap_nW=gap, angles_deg=[az, el], predicted_nW=bounds)
            if el == 0 and (linear is None or gap > linear):
                linear = gap
    return dict(best, linear_gap_nW=linear)


def electron_budget(plan, relative=.02, rms_multiple=3):
    """Check independent repeated light/blank sets at the selected analyzer."""
    from read_envelope import exposure

    # Undo the readout-error expansion. This example has zero additive floor.
    bounds = plan["predicted_nW"]
    powers = [min(r[0] for r in bounds)*(1+relative),
              max(r[1] for r in bounds)*(1-relative)]
    factor = .6 * 532e-18 / (6.62607015e-34 * 299792458)
    signal = [v*factor for v in powers]
    # Relative to true P, |y-P| <= e P/(1+e) implies |y-P| <= e y.
    target = rms_multiple*(1+relative)/relative
    settings = dict(source="synthetic 532 nm analyzer", blanks=4, dark_e_s=200,
                    read_rms_e=3, signal_delivery=1., pump_delivery=0.,
                    mean_limit_e=20000, time_range_s=[1e-7, .01])
    for repeats in range(1, 101):
        budget = exposure(signal, [0., 0.], dict(settings, target_snr=target/sqrt(repeats)))
        if budget["common_time_s"] is not None:
            lo, hi = budget["common_time_s"]
            # Independent variance at both limiting count rates. Each repeat
            # must use separate blanks for the square-root improvement.
            def snr(n, t):
                electrons = t*signal[0]
                return sqrt(n)*electrons/sqrt(electrons + 1.25*(200*t+9))

            assert abs(snr(repeats, lo)-target) < 1e-8
            assert snr(repeats-1, hi) < target <= snr(repeats, hi)
            assert abs(hi*(signal[1]+200)-20000) < 1e-7
            return dict(signal_nW=powers, repeats=repeats, target_snr=target,
                        per_frame_s=[lo, hi], minimum_open_s=5*repeats*lo)
    raise ValueError("no common exposure within the repeat budget")


if __name__ == "__main__":
    # Frozen synthetic readings, radius 60 nm and gap 20 nm.
    observed = [26.68857674, 6.59350707, .62226133]
    grid = list(product(range(50, 71, 5), range(0, 41, 10)))
    models = list(predict(grid))
    for channels, leak, count in [(1, 0, 25), (2, 0, 4), (3, 0, 1), (3, .01, 2)]:
        out = compatible(models, observed[:channels], .02, leak)
        assert len(out) == count
        assert any(row["radius_nm"] == 60 and row["gap_nm"] == 20
                   and row["irradiance_W_m2"][0] <= 1000 <= row["irradiance_W_m2"][1]
                   for row in out)
        print(json.dumps(dict(channels=channels, leakage=leak, count=count,
                              candidates=out if channels > 1 else None)))

    survivors = compatible(models, observed[:2], .02, 0)
    for leak, floor in [(.0005, 0), (.001, 0), (.0005, .002)]:
        plan = design(models, survivors, leak, .5, .02, floor)
        assert plan["linear_gap_nW"] < 0
        assert (plan["gap_nW"] > 0) == (leak == .0005 and floor == 0)
        print(json.dumps(dict(analyzer=plan, leakage=leak, floor_nW=floor)))

        if plan["gap_nW"] > 0:
            budget = electron_budget(plan)
            assert budget["repeats"] == 3
            print(json.dumps(dict(analyzer_exposure=budget)))

    nominal = dict(models)[60, 20]
    neighbor = dict(predict([(60, 21)]))[60, 21]
    limits = ratio_extrema(nominal, neighbor)
    assert .98 < limits[0] < .99 and 1 < limits[1] < 1.02
    assert .98 < neighbor[0]/nominal[0] < 1.02
    print(json.dumps(dict(gap_nm=[20, 21], analyzer_ratio=limits)))
