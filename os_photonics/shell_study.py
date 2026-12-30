"""Installed two-resolution vector shell study, including optional dependency diagnostics."""
import json
from math import isfinite
import sys


def _pair(value):
    if not isinstance(value, list) or len(value) != 2 or not all(
            type(x) in (int, float) and isfinite(x) for x in value):
        raise ValueError("expected finite [real, imaginary]")
    return complex(*value)


def _grid(grid, keys):
    if (not isinstance(grid, dict) or set(grid) != set(keys)
            or not all(type(v) is int and v > 0 for v in grid.values())):
        raise ValueError("expected positive integer resolution settings")


def compare(*, source, radius_nm, wavelength_nm, core, harmonics, beam,
            coarse, fine, limits):
    """Compare prescribed grid refinements. Limits are caller supplied."""
    axes = ("order", "radial", "polar", "azimuth")
    required = ("force_N", "torque_Nm", "net_W", "heat_W", "mode_l1_W", "balance_W")
    if (not isinstance(source, str) or not source.strip() or not isinstance(beam, dict)
            or not isinstance(harmonics, list) or not isinstance(limits, dict)
            or set(limits) != set(required) or not all(type(v) in (int, float) and isfinite(v)
                                                       and v >= 0 for v in limits.values())):
        raise ValueError("expected source, harmonic list, beam and nonnegative SI limits")
    focused = "power_W" in beam
    if focused:
        axes += ("pupil_radial", "pupil_azimuth")
    _grid(coarse, axes)
    _grid(fine, axes)
    if not all(fine[k] > coarse[k] for k in axes):
        raise ValueError("increase every resolution for the joint comparison")
    n = _pair(core)
    terms = []
    for term in harmonics:
        if (set(term) != {"order", "amplitude", "angle_deg"}
                or type(term["order"]) is not int or term["order"] < 0
                or not isfinite(term["angle_deg"])):
            raise ValueError("expected nonnegative integer order, amplitude and angle_deg")
        terms.append((term["order"], _pair(term["amplitude"]), term["angle_deg"]))
    try:
        import numpy as np
        from .vector_shell import solve
        from .shell_beams import cone
    except ImportError as exc:
        return dict(status="unsupported", source=source,
                    reason="Install numpy and scipy>=1.15 for vector shells", detail=str(exc))

    def profile(p):
        xy = p[..., 0]+1j*p[..., 1]
        change = np.zeros_like(xy)
        for j, amp, angle in terms:
            change += amp*(xy**j*np.exp(-1j*j*np.deg2rad(angle))).real
        return n+(2*np.linalg.norm(p, axis=-1)-1)*change

    def evaluate(grid):
        grid = grid.copy()
        if focused:
            illumination = cone(**beam, wavelength_nm=wavelength_nm,
                                radial=grid.pop("pupil_radial"), azimuth=grid.pop("pupil_azimuth"))
        else:
            if set(beam) != {"spin", "counter", "irradiance_W_m2"}:
                raise ValueError("expected circular standing pair or focused beam")
            illumination = dict(beam, wavelength_nm=wavelength_nm, counter=_pair(beam["counter"]))
        return solve(**grid, **illumination, radius_nm=radius_nm, core=n, shell_index=profile)

    def summary(row):
        return dict(force_N=row["force_N"].tolist(), torque_Nm=row["torque_vector_Nm"].tolist(),
                    net_W=float(row["net_W"]), heat_W=float(row["heat_W"]),
                    m=row["m"].tolist(), power_W=row["power_W"].tolist(),
                    iterations=row["iterations"], relative_change=float(row["relative_change"]))

    try:
        low, high = evaluate(coarse), evaluate(fine)
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        return dict(status="unresolved", source=source, reason=str(exc))
    pad = fine["order"]-coarse["order"]
    error = dict(force_N=max(abs(high["force_N"]-low["force_N"])),
                 torque_Nm=max(abs(high["torque_vector_Nm"]-low["torque_vector_Nm"])),
                 net_W=abs(high["net_W"]-low["net_W"]), heat_W=abs(high["heat_W"]-low["heat_W"]),
                 mode_l1_W=sum(abs(high["power_W"]-np.pad(low["power_W"], pad))),
                 balance_W=max(abs(v["net_W"]-v["heat_W"]) for v in (low, high)))
    failed = [k for k in required if not error[k] <= limits[k]]
    return dict(status="unresolved" if failed else "within_limits", source=source,
                coarse=summary(low), fine=summary(high), failed=failed, limits=limits,
                errors={k: float(v) for k, v in error.items()})


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
