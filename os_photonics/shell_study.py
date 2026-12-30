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
            coarse, fine, limits, mode_limits=()):
    """Compare prescribed grid refinements. Limits are caller supplied."""
    axes = ("order", "radial", "polar", "azimuth")
    required = ("force_N", "torque_Nm", "net_W", "heat_W", "mode_l1_W", "balance_W")
    if (not isinstance(source, str) or not source.strip() or not isinstance(beam, dict)
            or not isinstance(harmonics, list) or not isinstance(limits, dict)
            or set(limits) != set(required) or not all(type(v) in (int, float) and isfinite(v)
                                                       and v >= 0 for v in limits.values())):
        raise ValueError("expected source, harmonic list, beam and nonnegative SI limits")
    if not isinstance(mode_limits, (list, tuple)):
        raise ValueError("expected a list of signed mode checks")
    modes = set()
    for row in mode_limits:
        if (not isinstance(row, dict) or set(row) != {"m", "min_power_W", "relative_field", "relative_power"}
                or type(row["m"]) is not int or row["m"] in modes
                or any(type(v) not in (int, float) or not isfinite(v) or v < 0
                       for k, v in row.items() if k != "m")):
            raise ValueError("expected distinct signed m and nonnegative power floor and tolerances")
        modes.add(row["m"])
    focused = "power_W" in beam
    if focused:
        axes += ("pupil_radial", "pupil_azimuth")
    _grid(coarse, axes)
    _grid(fine, axes)
    if not all(fine[k] > coarse[k] for k in axes):
        raise ValueError("increase every resolution for the joint comparison")
    if any(abs(m) > coarse["order"] for m in modes):
        raise ValueError("both angular orders must include all requested modes")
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
    selected = {}
    if mode_limits:
        rows = [_channel(low, high, row) for row in mode_limits]
        selected["mode_checks"] = rows
        failed.extend(f"m={row['m']}" for row in rows if not row["passed"])
    return dict(status="unresolved" if failed else "within_limits", source=source, **selected,
                coarse=summary(low), fine=summary(high), failed=failed, limits=limits,
                errors={k: float(v) for k, v in error.items()})


def _channel(low, high, limits):
    import numpy as np

    m = limits["m"]
    degrees = np.arange(max(1, abs(m)), high["radiation"]["order"]+1)

    def select(row):
        r = row["radiation"]
        use = degrees <= r["order"]
        # Each degree l occupies indices l²−1 through (l+1)²−2.
        indices = degrees[use]*(degrees[use]+1)+m-1
        field = np.zeros((len(degrees), 2), complex)
        field[use] = np.column_stack([r[k][indices] for k in ("U_nm", "V_nm")])
        return field, float(row["power_W"][r["order"]+m])

    a, p = select(low)
    b, q = select(high)
    resolved = min(p, q) > limits["min_power_W"]
    field = float(np.linalg.norm(a-b)/np.linalg.norm(b)) if resolved else None
    power = abs(p/q-1) if resolved else None
    ok = resolved and field <= limits["relative_field"] and power <= limits["relative_power"]

    def pairs(v):
        return np.stack([v.real, v.imag], axis=-1).tolist()

    return dict(m=m, limits=limits, resolved=resolved, passed=bool(ok), degrees=degrees.tolist(),
                coarse_nm=pairs(a), fine_nm=pairs(b), coarse_W=p, fine_W=q,
                relative_field=field, relative_power=power)


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
