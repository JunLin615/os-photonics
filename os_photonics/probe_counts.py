"""Two-quadrature calibration of passive coherent receivers from raw counts."""
from math import hypot, isfinite, log, sqrt, ulp
from .count_limits import _mean_interval


def infer(*, counts, photons, alpha, phase_error_rad=0.):
    """Rows are [0+,0-,90+,90-]. Return conjugated port responses and disk radii.

    Equal known effective input and reference photons per phase. Each
    balanced pair shares an arbitrary common dark mean. Unit probes
    and a passive port imply |response| <= 1.
    """
    if (not counts or not 0 < alpha < 1 or not 0 < photons < float("inf")
            or not isfinite(phase_error_rad) or phase_error_rad < 0):
        raise ValueError("invalid exposure or uncertainty")
    threshold = log(8*len(counts))-log(alpha)
    centers, errors, intervals = [], [], []
    for row in counts:
        if len(row) != 4 or any(type(n) is not int or not 0 <= n <= 10**15 for n in row):
            raise ValueError("expected four nonnegative integer counts through 10^15")
        means = [_mean_interval(n, threshold) for n in row]
        intervals.append(means)
        center, width = [], []
        for i in (0, 2):
            (a, b), (c, d) = means[i:i+2]
            lo, hi = (a-d)/(2*photons), (b-c)/(2*photons)
            center.append((lo+hi)/2)
            width.append((hi-lo)/2)
        noise = hypot(*width)
        # Each phase rotation introduces a coordinate error <= delta |z|.
        # Recover a bound on |z| from the perturbed center and passivity.
        rho = min(2., phase_error_rad)*sqrt(2.)
        magnitude = min(1., (hypot(*center)+noise)/(1-rho)) if rho < 1 else 1.
        error = noise+rho*magnitude
        if not isfinite(error+hypot(*center)):
            raise ArithmeticError("unresolved count scaling")
        centers.append(complex(center[0], -center[1]))
        errors.append(error+32*ulp(max(1., error, hypot(*center))))
    return dict(centers=centers, errors=errors, intervals=intervals, alpha=alpha)


def pilot(*, counts, photons, pilot_counts, pilot_photons, alpha, differential_rad,
          timing=None):
    """Remove one shared phase per probe using simultaneous unit pilot rows.

    Pilot and signal must undergo the same rotation up to differential_rad.
    Both count matrices use infer conventions, including balanced dark means.
    The confidence budget is split equally. No Gaussian phase approximation.
    """
    from math import asin

    if (len(counts) != len(pilot_counts) or not 0 < alpha < 1
            or not 0 <= differential_rad < float("inf")):
        raise ValueError("expected aligned pilot rows and a phase mismatch bound")
    signal_phase = pilot_phase = 0.
    if timing is not None:
        keys = {"signal_half_s", "pilot_half_s", "midpoint_lag_s", "max_rate_rad_s"}
        if (not isinstance(timing, dict) or set(timing) != keys
                or any(type(v) not in (int, float) or not 0 <= v < float("inf")
                       for v in timing.values())):
            raise ValueError("expected nonnegative timing bounds and common phase rate")
        rate = timing["max_rate_rad_s"]
        signal_phase = rate*timing["signal_half_s"]
        pilot_phase = rate*timing["pilot_half_s"]
        differential_rad += rate*timing["midpoint_lag_s"]
        if not isfinite(differential_rad):
            raise ValueError("unresolved phase lag")
    signal = infer(counts=counts, photons=photons, alpha=alpha/2, phase_error_rad=signal_phase)
    monitor = infer(counts=pilot_counts, photons=pilot_photons, alpha=alpha/2,
                    phase_error_rad=pilot_phase)
    if any(abs(abs(z)-1) > e for z, e in zip(monitor["centers"], monitor["errors"])):
        return dict(status="incompatible")
    if any(abs(z) <= e for z, e in zip(monitor["centers"], monitor["errors"])):
        return dict(status="unresolved")
    centers, errors, angles = [], [], []
    for z, e, a, r in zip(signal["centers"], signal["errors"],
                          monitor["centers"], monitor["errors"]):
        # Tangents from zero to the pilot disk bound its argument.
        angle = asin(min(1., r/abs(a)))
        corrected = z*(a.conjugate()/abs(a))
        _, bound = common_phase(center=corrected, radius=e, half_rad=angle+differential_rad)
        centers.append(corrected)
        errors.append(bound+32*ulp(max(1., bound, abs(z))))
        angles.append(angle)
    return dict(status="outer_bound", centers=centers, errors=errors,
                pilot_half_rad=angles, alpha=alpha, intervals=signal["intervals"],
                monitor_intervals=monitor["intervals"])


def common_phase(*, center, radius, half_rad):
    """Move one projected disk through a common unknown phase in ±half_rad.

    Return a containing disk with the original center. The disk uncertainty
    itself is rotationally invariant. Apply only after coherent summation.
    """
    from math import sin, pi, nextafter, inf
    z, r, h = complex(center), float(radius), float(half_rad)
    if not (isfinite(abs(z)) and 0 <= r < inf and 0 <= h < inf):
        raise ValueError("expected finite disk and nonnegative phase half width")
    if h == 0 or not z:
        return z, r
    distance = 2*sin(min(pi, h)/2)*abs(z)
    bound = nextafter(r+distance+4*ulp(distance), inf)
    if not isfinite(bound):
        raise ArithmeticError("unresolved phase radius")
    return z, bound


def calibrate(*, source, kind, counts, photons, alpha, phase_error_rad,
              wavelength_nm, band_deg, stationary, balanced, unsaturated,
              poisson, orthonormal, equal_dark, monitor=None):
    """Calibrate a passive single port using ordered pairs of Legendre probes."""
    from math import fsum
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not 0 < wavelength_nm < float("inf") or len(band_deg) != 2
            or not 0 <= band_deg[0] < band_deg[1] <= 180 or len(counts) % 2
            or not all(x is True for x in (stationary, balanced, unsaturated,
                                             poisson, orthonormal, equal_dark))):
        raise ValueError("require provenance, paired probes and a declared balanced count model")
    metadata = {}
    if monitor is None:
        fit = infer(counts=counts, photons=photons, alpha=alpha, phase_error_rad=phase_error_rad)
    else:
        keys = {"counts", "photons", "differential_rad", "unit"}
        if not isinstance(monitor, dict) or phase_error_rad != 0 or monitor.get("unit") is not True:
            raise ValueError("expected a unit pilot with separate differential uncertainty")
        if "timing" in monitor:
            if set(monitor) != keys | {"timing"} or monitor["timing"] is None:
                raise ValueError("require explicit timing bounds instead of synchronous flags")
            metadata["timing"] = monitor["timing"]
        elif (set(monitor) != keys | {"synchronous", "paired_rotation"}
              or not all(monitor[k] is True for k in ("synchronous", "paired_rotation"))):
            raise ValueError("require synchronous unit pilot and common quadrature rotations")
        fit = pilot(counts=counts, photons=photons, alpha=alpha, pilot_counts=monitor["counts"],
                    pilot_photons=monitor["photons"], differential_rad=monitor["differential_rad"],
                    timing=monitor.get("timing"))
        metadata.update(differential_rad=monitor["differential_rad"], pilot_photons=monitor["photons"])
        if fit["status"] != "outer_bound":
            return dict(source=source, kind=kind, wavelength_nm=wavelength_nm, band_deg=band_deg,
                        status=fit["status"], reason="unit_pilot", alpha=alpha, **metadata)
    lower = fsum(max(0., abs(z)-e)**2 for z, e in zip(fit["centers"], fit["errors"]))
    if not isfinite(lower):
        raise ArithmeticError("unresolved passive norm")
    lower = max(0., lower-32*ulp(max(1., lower)))
    rows = [dict(degree=i//2, component=("S1", "S2")[i % 2], center=[z.real, z.imag],
                 radius=fit["errors"][i], mean_intervals=list(map(list, fit["intervals"][i])))
            for i, z in enumerate(fit["centers"])]
    if monitor is not None:
        for i, row in enumerate(rows):
            row.update(pilot_half_rad=fit["pilot_half_rad"][i],
                       pilot_intervals=list(map(list, fit["monitor_intervals"][i])))
    return dict(source=source, kind=kind, wavelength_nm=wavelength_nm, band_deg=band_deg, **metadata,
                status="incompatible" if lower > 1 else "outer_bound",
                phase_error_rad=phase_error_rad, alpha=alpha, probes=rows,
                minimum_power_lower=lower, spare_norm_upper=None if lower > 1 else sqrt(1-lower))


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(calibrate(**json.load(sys.stdin)), allow_nan=False))
