"""Check separate gate permutations of signal and pilot count matrices."""
from fractions import Fraction as F
from itertools import product
from math import nextafter

from flint import arb, ctx
from .line_segments import replay
from .line_readback import render_force
from .radial_enclosure import _real


def orders(blocks, minimum_photons, alpha):
    """Allow any nonnegative dark counts and a calibrated unit phase response.

    In each row the four Poisson means sum to at least four times
    the effective photon level. Use simultaneous one-sided upper
    confidence limits on individual arms. Independence is unnecessary.
    """
    if (len(blocks) != 2 or not blocks[0] or len(blocks[0]) != len(blocks[1])
            or len(minimum_photons) != 2 or any(type(n) is not int or not 0 <= n <= 10**15
                                               for n in minimum_photons)
            or type(alpha) not in (float, int) or not 1e-12 <= alpha < 1):
        raise ValueError("require two aligned gate records, integer exposures and valid risk")
    threshold = (arb(8*len(blocks[0]))/arb(str(alpha))).log()

    def upper(row):
        if len(row) != 4 or any(type(n) is not int or not 0 <= n <= 10**15 for n in row):
            raise ValueError("require four valid quadrature counts")
        return sum(n+threshold+(2*n*threshold+threshold**2).sqrt() for n in row)

    limits = [[upper(row) for row in block] for block in blocks]
    return [p for p in ((0, 1), (1, 0))
            if all(not value < 4*n for i, n in zip(p, minimum_photons) for value in limits[i])]


def analyze(*, basis, frame, label_alpha, independent_schedule, bits=224):
    """Keep timestamps, weights and exposures fixed. Only reassign raw matrices."""
    phases = frame["phases"]
    flags = ("synchronous", "unit", "matched_phase", "balanced", "poisson", "unsaturated", "equal_dark")
    if (independent_schedule is not True or len(phases) != 2 or type(bits) is not int
            or not 96 <= bits <= 512 or any("backgrounds" in p or any(p.get(flag) is not True for flag in flags)
                                          for p in phases)
            or type(label_alpha) is not float or type(frame["alpha"]) is not float
            or not 2e-12 < label_alpha < frame["alpha"] < 1):
        raise ValueError("require an independent physical schedule, synchronous unit monitors and label risk")
    budget = F(str(frame["alpha"]))-F(str(label_alpha))
    remaining = nextafter(float(budget), 0.)
    if remaining < 2e-12:
        raise ValueError("insufficient risk for force inference")
    with ctx.workprec(bits):
        def candidates(field, dose):
            return orders([p[field] for p in phases], [p[dose] for p in phases],
                          nextafter(label_alpha/2, 0.))

        signal = candidates("counts", "photons")
        pilot = candidates("pilot_counts", "pilot_photons")
        report = dict(source=frame["source"], kind=frame["kind"], alpha=frame["alpha"],
                      label_alpha=label_alpha, force_alpha=remaining, candidates=[])
        for a, b in product(signal, pilot):
            gates = [dict(p, counts=phases[i]["counts"], pilot_counts=phases[j]["pilot_counts"])
                     for p, i, j in zip(phases, a, b)]
            result = replay(basis=basis, bits=bits, **dict(frame, phases=gates, alpha=remaining))
            report["candidates"].append(dict(signal=list(a), pilot=list(b), result=result))
        return _combine(report, frame["floor_N"])


def _combine(report, floor_N):
    results = [r["result"] for r in report["candidates"]]
    if all(r["status"] == "incompatible" for r in results):
        return dict(report, status="incompatible")
    if any("force_N" not in r for r in results):
        return dict(report, status="unresolved")
    hull = []
    for row in zip(*(r["force_N"] for r in results)):
        v = arb(row[0])
        for x in row[1:]:
            v = v.union(arb(x))
        hull.append(v)
    text, signs = render_force(hull, _real(floor_N))
    status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
    return dict(report, status=status, force_N=text, signs=signs)


def selective_order(high, low, difference, risk):
    """Check a symmetric two-sided acceptance rule at the observed absolute gap."""
    if not (high >= low > 0 and type(difference) is int and difference >= 0 and 0 < risk < 1):
        raise ValueError("require positive ordered means, absolute integer gap and valid risk")
    # At each nonzero gap k, wrong/right probability = (low/high)^k.
    return difference > 0 and difference*(high/low).log() > ((1-risk)/risk).log()


def sorted_replay(*, basis, frame, dark, label_alpha, independent_arms, whole_records,
                  independent_schedule, bits=224, selective=False):
    """Use a calibrated high-then-low exposure schedule and whole-record swaps.

    Inputs retain photons and pilot_photons in physical order. Both count
    matrices within a record must move together. All arms have the same
    known dark mean and independent Poisson noise.
    """
    from .line_label_risk import order_risk

    phases = frame["phases"]
    flags = ("synchronous", "unit", "matched_phase", "balanced", "poisson", "unsaturated", "equal_dark")
    if (type(selective) is not bool or len(phases) != 2 or type(bits) is not int or not 96 <= bits <= 512
            or any(x is not True for x in (independent_arms, whole_records, independent_schedule))
            or any("backgrounds" in p or any(p.get(f) is not True for f in flags) for p in phases)
            or type(label_alpha) is not float or type(frame["alpha"]) is not float
            or not 0 < label_alpha < frame["alpha"] < 1):
        raise ValueError("require a full independent dose and noise calibration")
    doses = [p["photons"] for p in phases]
    if (any(type(v) is not int for p in phases for v in (p["photons"], p["pilot_photons"]))
            or any(p["photons"] != p["pilot_photons"] for p in phases)
            or not doses[0] >= doses[1] > 0 or sum(doses) % 2):
        raise ValueError("require equal signal and pilot levels with integer mean and high dose first")
    totals = []
    for p in phases:
        if any(len(p[f]) != len(basis[0]) for f in ("counts", "pilot_counts")):
            raise ValueError("require aligned wavelengths")
        totals.append(sum(sum(row) for f in ("counts", "pilot_counts") for row in p[f]))
    remaining = nextafter(float(F(str(frame["alpha"]))-F(str(label_alpha))), 0.)
    with ctx.workprec(bits):
        contrast = F(doses[0]-doses[1], sum(doses))
        _, upper = order_risk(photons=sum(doses)//2, arms=8*len(basis[0]), dark=dark, tag_ppm=10**6*contrast)
        options = [(0, 1), (1, 0)]
        strategy = "both"
        if upper < arb(str(label_alpha)) and totals[0] != totals[1]:
            strategy = "fixed"
        elif selective and doses[0] > doses[1]:
            high, low = [8*len(basis[0])*(n+arb(str(F(dark)))) for n in doses]
            if selective_order(high, low, abs(totals[1]-totals[0]), arb(str(label_alpha))):
                strategy = "selective"
        if strategy != "both":
            options = [options[int(totals[1] > totals[0])]]
        report = dict(source=frame["source"], kind=frame["kind"], alpha=frame["alpha"],
                      label_alpha=label_alpha, force_alpha=remaining, totals=totals, candidates=[],
                      order_error_bound=upper.str(more=True))
        if selective:
            report["strategy"] = strategy
        for order in options:
            gates = [dict(p, counts=phases[i]["counts"], pilot_counts=phases[i]["pilot_counts"])
                     for p, i in zip(phases, order)]
            result = replay(basis=basis, bits=bits, **dict(frame, phases=gates, alpha=remaining))
            report["candidates"].append(dict(order=list(order), result=result))
        return _combine(report, frame["floor_N"])
