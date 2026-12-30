"""Replay one power/phase calibration against two specified radial models."""
import json
from math import isfinite
import sys
from flint import arb, ctx
from .probe_counts import pilot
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


def replay(*, basis, source, kind, power, phase, alpha, floor_N, bits=224, unit_projection=False):
    """One risk budget per acquisition. Keep the originating request with the result."""
    if (kind not in ("synthetic", "measured") or not isinstance(source, str) or not source.strip()
            or type(bits) is not int or not 96 <= bits <= 512 or not 1e-12 <= alpha < 1
            or len(basis) != 2 or any(len(y) != len(power["counts"]) for y in basis)
            or len(phase["counts"]) != len(power["counts"])
            or type(unit_projection) is not bool
            or (phase.get("synchronous") is not True if "timing" not in phase else
                "synchronous" in phase or phase["timing"] is None)
            or not all(phase.get(k) is True for k in ("unit", "matched_phase",
                                                   "balanced", "poisson", "unsaturated", "equal_dark"))):
        raise ValueError("require aligned calibrated line observations")
    data = {k: phase[k] for k in ("counts", "photons", "pilot_counts", "pilot_photons",
                                  "differential_rad")}
    out = dict(source=source, kind=kind, alpha=alpha)
    angles = pilot(**data, alpha=alpha/2, timing=phase.get("timing"))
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
        sine = []
        for z, e in zip(angles["centers"], angles["errors"]):
            if not isfinite(abs(z)+e):
                raise ArithmeticError("nonfinite calibration")
            disk = arb(z.imag, e)
            if abs(abs(z)-1) > e or not disk.overlaps(arb(0, 1)):
                return dict(out, status="incompatible", reason="unit signal")
            disk = disk.intersection(arb(0, 1))
            if unit_projection and (disk > 0 or disk < 0):
                # Intersect the sine strip with |sin| from the cosine strip.
                x = arb(z.real, e)
                y = (1-x*x).nonnegative_part().sqrt()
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
            signs = [1 if v > floor else -1 if v < -floor else 0 for v in values]
            status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
            return dict(status=status, signs=signs, force_N=render(values))

        return dict(out, **evaluate(sine), assumed_i=evaluate([arb(1)]*len(sine)),
                    power_ratio=render(ratios), imaginary=render(sine))


def solve(*, setup, frames):
    if not frames:
        raise ValueError("supply at least one acquisition")
    basis = prepare(**setup)
    return [replay(basis=basis, **row, bits=setup.get("bits", 224)) for row in frames]


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
