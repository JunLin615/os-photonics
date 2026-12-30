"""Replay one power/phase calibration against two specified radial models."""
import json
from math import isfinite, ulp
import sys
from flint import arb, ctx
from .line_readback import render_force
from .probe_counts import pilot, infer
from .standing_lines import dark_ratios, power_ratios, referenced_ratios, timed_ratios
from .radial_enclosure import _real, enclose


def prepare(*, radius_nm, models, lines, bits=224):
    """Precompute (forward, counter-i) forces for reuse. All input scales decimal."""
    if (len(models) != 2 or not lines or type(bits) is not int or not 96 <= bits <= 512
            or any(set(m) != {"core", "edge"} for m in models)
            or any(set(l) != {"wavelength_nm", "irradiance_W_m2"} for l in lines)):
        raise ValueError("expected two models and one or more vacuum lines")

    def pair(model, line):
        return tuple(enclose(**model, **line, radius_nm=radius_nm, counter=(0, q),
                             order=10, steps=20, degree=64, bits=bits)["force_N"]
                     for q in (0, 1))

    return tuple(tuple(pair(m, line) for line in lines) for m in models)


def integrated_pilot(*, counts, photons, pilot_counts, pilot_photons, alpha, differential_rad,
                     timing, backgrounds=None, motion=None):
    """Recover means of unit line phasors with a drifting readout reference.

    Both quadratures must share the normalized weights within each exposure.
    The pilot may have different weights within the declared transport budget.
    """
    if (not isinstance(timing, dict) or set(timing) != {"weight_distance_s", "max_rate_rad_s",
                                                        "common_quadrature_weights"}
            or timing["common_quadrature_weights"] is not True
            or len(counts) != len(pilot_counts) or not 0 < alpha < 1):
        raise ValueError("require aligned integrated pilot exposures")
    rate, distance = timing["max_rate_rad_s"], timing["weight_distance_s"]
    if not all(type(x) in (float, int) and 0 <= x < float("inf")
               for x in (rate, distance, differential_rad)):
        raise ValueError("require finite nonnegative drift and weight mismatch bounds")
    mismatch = min(2., rate*distance+differential_rad)
    minimum = 1.
    if motion is not None:
        if (not isinstance(motion, dict)
                or set(motion) != {"optical_span_rad", "signal_width_s", "matched_force_weights",
                                   "constant_power_ratio"}
                or motion["matched_force_weights"] is not True or motion["constant_power_ratio"] is not True
                or any(type(motion[k]) not in (int, float) or not 0 <= motion[k] < float("inf")
                       for k in ("optical_span_rad", "signal_width_s"))):
            raise ValueError("require phase span, gate width, matched force weights and constant ratio")
        # The RMS distance to the phasor at the arc midpoint is at most
        # half its span. Bound E[ua]-E[u]E[a] by Cauchy-Schwarz.
        half = min(2., motion["optical_span_rad"]/2)
        mismatch = min(2., mismatch+min(1., half)*min(1., rate*motion["signal_width_s"]/2))
        minimum = max(0., 1-half**2/2-8*ulp(1.))
    if backgrounds is None:
        signal = infer(counts=counts, photons=photons, alpha=alpha/2)
        monitor = infer(counts=pilot_counts, photons=pilot_photons, alpha=alpha/2)
    else:
        from .quadrature_dark import infer as corrected
        if set(backgrounds) != {"signal", "pilot"}:
            raise ValueError("supply shuttered counts for signal and pilot")
        signal = corrected(counts=counts, photons=photons, alpha=alpha/2, **backgrounds["signal"])
        monitor = corrected(counts=pilot_counts, photons=pilot_photons, alpha=alpha/2,
                            **backgrounds["pilot"])
        if signal["status"] != "outer_bound" or monitor["status"] != "outer_bound":
            return dict(status="incompatible")
    centers, errors = [], []
    for z, e, a, r in zip(signal["centers"], signal["errors"],
                          monitor["centers"], monitor["errors"]):
        if abs(a) > 1+r or abs(z) > 1+e:
            return dict(status="incompatible")
        if abs(a) <= r:
            return dict(status="unresolved")
        # For the true mean phasor u, |z - u*a| <= e + r + mismatch.
        # Do not normalize the pilot to unit magnitude after averaging.
        center = z/a
        error = (e+r+mismatch+32*ulp(max(1., mismatch)))/abs(a)
        if not isfinite(abs(center)+error):
            return dict(status="unresolved")
        centers.append(center)
        errors.append(error+32*ulp(max(1., abs(center), error)))
    result = dict(status="outer_bound", centers=centers, errors=errors)
    if motion is not None:
        result["minimum_modulus"] = minimum
    return result


def replay(*, basis, source, kind, power, phase, alpha, floor_N, bits=224, unit_projection=False):
    """One risk budget per acquisition. Keep the originating request with the result."""
    use_blanks = "backgrounds" in phase
    imbalance = "arm_errors" in phase
    if "arm_box" in phase and not imbalance:
        raise ValueError("arm box requires explicit detector error bounds")
    if imbalance and (phase.get("direction_only") is not True or phase["arm_errors"] is None):
        raise ValueError("arm errors require direction-only phase monitoring")
    if (kind not in ("synthetic", "measured") or not isinstance(source, str) or not source.strip()
            or type(bits) is not int or not 96 <= bits <= 512 or not 1e-12 <= alpha < 1
            or len(basis) != 2 or any(len(y) != len(power["counts"]) for y in basis)
            or len(phase["counts"]) != len(power["counts"])
            or type(unit_projection) is not bool
            or (phase.get("synchronous") is not True if "timing" not in phase else
                "synchronous" in phase or phase["timing"] is None)
            or phase.get("equal_dark") is not (not use_blanks and not imbalance)
            or not all(phase.get(k) is True for k in ("unit", "matched_phase",
                                                   "balanced", "poisson", "unsaturated"))):
        raise ValueError("require aligned calibrated line observations")
    data = {k: phase[k] for k in ("counts", "photons", "pilot_counts", "pilot_photons",
                                  "differential_rad")}
    out = dict(source=source, kind=kind, alpha=alpha)
    timing = phase.get("timing")
    integrated = isinstance(timing, dict) and "weight_distance_s" in timing
    if use_blanks:
        if not integrated or not isinstance(phase["backgrounds"], dict):
            raise ValueError("use shuttered quadratures with integrated pilot timing")
        data["backgrounds"] = phase["backgrounds"]
    if "motion" in phase:
        if not integrated or phase["motion"] is None:
            raise ValueError("optical motion requires an integrated pilot")
        data["motion"] = phase["motion"]
    recover = integrated_pilot if integrated else pilot
    if "direction_only" in phase:
        from .line_phase_direction import directions
        if phase["direction_only"] is not True or "timing" in phase or use_blanks:
            raise ValueError("direction-only readout requires synchronous balanced pairs")
        if imbalance:
            data["arm_errors"] = phase["arm_errors"]
            data["arm_box"] = phase.get("arm_box", False)
        recover = directions
    angles = recover(**data, alpha=alpha/2, timing=timing)
    if angles["status"] != "outer_bound":
        return dict(out, status=angles["status"], reason="pilot")
    with ctx.workprec(bits):
        floor = _real(floor_N)
        if not floor >= 0:
            raise ValueError("require a nonnegative force floor")
        fit = dark_ratios if "dark_counts" in power else power_ratios
        if "reference" in power:
            fit = referenced_ratios
        if "calibration" in power:
            if "reference" in power:
                raise ValueError("choose one calibration model")
            fit = timed_ratios
        power_fit = fit(**power, alpha=str(alpha/2), bits=bits)
        if power_fit["status"] != "bounded":
            return dict(out, status=power_fit["status"], reason="power")
        minimum = angles.get("minimum_modulus", 1.)
        if "motion" in phase:
            out["minimum_modulus"] = minimum
        sine = []
        for z, e in zip(angles["centers"], angles["errors"]):
            if not isfinite(abs(z)+e):
                raise ArithmeticError("nonfinite calibration")
            disk = arb(z.imag, e)
            if abs(z)-1 > e or minimum-abs(z) > e or not disk.overlaps(arb(0, 1)):
                return dict(out, status="incompatible", reason="unit signal")
            disk = disk.intersection(arb(0, 1))
            if unit_projection and (disk > 0 or disk < 0):
                # Intersect the sine strip with |sin| from the cosine strip.
                x = arb(z.real, e)
                radius = arb(minimum).union(arb(1)) if minimum < 1 else arb(1)
                y = (radius*radius-x*x).nonnegative_part().sqrt()
                strip = y if disk > 0 else -y
                if not strip.overlaps(disk):
                    return dict(out, status="incompatible", reason="unit projection")
                disk = disk.intersection(strip)
            sine.append(disk)
        ratios = power_fit["ratios"]

        def render(values):
            if unit_projection or fit is not power_ratios or "timing" in phase:
                return [v.str(more=True) for v in values]
            return list(map(str, values))

        def evaluate(factors):
            values = [sum(a*(1-p)+b*s*p.nonnegative_part().sqrt()
                          for (a, b), p, s in zip(row, ratios, factors)) for row in basis]
            if not all(v.is_finite() for v in values):
                raise ArithmeticError("unresolved forces")
            more = unit_projection or fit is not power_ratios or "timing" in phase
            formatted, signs = render_force(values, floor, more)
            status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
            return dict(status=status, signs=signs, force_N=formatted)

        return dict(out, **evaluate(sine), assumed_i=evaluate([arb(1)]*len(sine)),
                    power_ratio=render(ratios), imaginary=render(sine))


def solve(*, setup, frames):
    if not frames:
        raise ValueError("supply at least one acquisition")
    basis = prepare(**setup)
    return [replay(basis=basis, **row, bits=setup.get("bits", 224)) for row in frames]


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
