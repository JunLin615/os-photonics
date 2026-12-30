"""Portable axial response forms, fixed wavelength and geometry."""
from math import isfinite

KEYS = ("axial_N", "torque_Nm", "net_W", "other_W")
CONVENTION = "vacuum exp(-iwt) sphere-center lab-xy +z,-z"


def _number(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("expected a finite JSON number")
    return x


def _check(table):
    if (table["schema"] != "axial-jones-1" or table["convention"] != CONVENTION
            or any(not isinstance(table[k], str) or not table[k].strip()
                   for k in ("source", "budget_source"))
            or any(_number(table[k]) <= 0 for k in ("radius_nm", "wavelength_nm",
                                                    "irradiance_W_m2", "squared_norm"))
            or set(table["forms"]) != set(KEYS) or set(table["operator_error"]) != set(KEYS)
            or any(_number(e) < 0 for e in table["operator_error"].values())):
        raise ValueError("invalid axial response metadata or budgets")
    for a in table["forms"].values():
        if len(a) != 4 or any(len(row) != 4 for row in a):
            raise ValueError("expected a four by four matrix")
        for i in range(4):
            for j in range(4):
                x, y = map(_number, a[i][j])
                if [x, -y] != list(a[j][i]):
                    raise ValueError("expected a Hermitian response")


def export(*, forms, radius_nm, wavelength_nm, irradiance_W_m2, squared_norm,
           source, operator_error, budget_source):
    """Pack four unit-norm forms and externally supplied spectral norm errors."""
    import numpy as np
    matrices = {}
    for key, value in forms.items():
        a = np.asarray(value, complex)
        matrices[key] = np.stack([a.real, a.imag], axis=-1).tolist()
    table = dict(schema="axial-jones-1", convention=CONVENTION, source=source,
                 radius_nm=radius_nm, wavelength_nm=wavelength_nm, squared_norm=squared_norm,
                 irradiance_W_m2=irradiance_W_m2, forms=matrices, budget_source=budget_source,
                 operator_error={k: float(v) for k, v in operator_error.items()})
    _check(table)
    return table


def solve(*, table, forward_fraction, tolerance, fraction_tolerance):
    """Bound each response over an allowed fraction interval, preserving diagnostics."""
    _check(table)
    lo, hi = map(_number, forward_fraction)
    if (not 0 <= lo <= hi <= 1 or _number(fraction_tolerance) < 0
            or set(tolerance) != set(KEYS) or any(_number(v) < 0 for v in tolerance.values())):
        raise ValueError("invalid split limits or numerical tolerances")
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package=exc.name)
    from .jones_split import interval

    result = {}
    total = table["squared_norm"]
    for key in KEYS:
        data = np.array(table["forms"][key], float)
        a = data[..., 0]+1j*data[..., 1]
        ends = interval(matrix=a, squared_norm=total, forward_fraction=[lo, hi])
        resolved = True
        for item in ends.values():
            v = item.pop("input_xy")
            item["input_xy"] = np.column_stack([v.real, v.imag]).tolist()
            p = item["fraction"]
            err = max(abs(np.vdot(v[:2], v[:2]).real/total-p),
                      abs(np.vdot(v[2:], v[2:]).real/total-(1-p)))
            item["fraction_error"] = float(err)
            resolved &= bool(err <= fraction_tolerance and abs(item["signed_gap"]) <= tolerance[key])
        padding = total*table["operator_error"][key]+tolerance[key]
        bounds = [ends["minimum"]["outer"]-padding, ends["maximum"]["outer"]+padding]
        if not np.isfinite(bounds).all():
            raise ArithmeticError("nonfinite response limits")
        result[key] = dict(resolved=resolved, endpoints=ends,
                           interval=bounds if resolved else None)
    return dict(status="computed" if all(v["resolved"] for v in result.values()) else "unresolved",
                table=table, forward_fraction=[lo, hi], tolerance=tolerance,
                fraction_tolerance=fraction_tolerance, results=result)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
