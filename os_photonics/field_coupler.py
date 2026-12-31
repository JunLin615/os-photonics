"""Coherent combination at an ideal polarization-independent two-port coupler."""
from math import fsum, isfinite, sqrt
import json
import sys

from . import solve as kernel
from .field_relay import solve as relay


def solve(*, source, wavelength_nm, arms, shape, dx_nm, dy_nm, target_origin_nm,
          steps, cross_fraction=.5, n=1):
    """Register two phase-locked input arms, then propagate both outputs."""
    if (not isinstance(source, str) or not source.strip() or
            not isinstance(arms, list) or len(arms) != 2 or
            type(cross_fraction) not in (int, float) or not 0 <= cross_fraction <= 1):
        raise ValueError("describe source, two arms and a power fraction in [0,1]")
    grids, reports = [], []
    for arm in arms:
        fields = {"dx_nm", "dy_nm", "ex", "ey", "field_unit_v_m"}
        if (not isinstance(arm, dict) or not fields | {"origin_nm", "phase_rad"} <= set(arm)
                or set(arm)-fields-{"origin_nm", "phase_rad", "magnification", "periodic_extension"}):
            raise ValueError("each arm needs calibrated transverse fields, origin and relative phase")
        plane = dict(wavelength_nm=wavelength_nm, n=n, **{k: arm[k] for k in fields})
        r = relay(plane=plane, shape=shape, dx_nm=dx_nm, dy_nm=dy_nm,
                  target_origin_nm=target_origin_nm, steps=[dict(gap_nm=0)],
                  **{k: v for k, v in arm.items() if k not in fields})
        grids.append(r.pop("request"))
        output = r.pop("output")
        r["image_W"] = None if output is None else output["diagnostics"]["incident"]["forward_W"]
        reports.append(r)
    report = dict(source=source, arms=reports, cross_fraction=cross_fraction,
                  target_origin_nm=target_origin_nm)
    if any(g is None for g in grids):
        return dict(report, status="incomplete_window", ports=None)

    t, c = sqrt(1-cross_fraction), 1j*sqrt(cross_fraction)
    ports = []
    for coeff in ((t, c), (c, t)):
        def sample(key, y, x):
            z = sum(a*g["field_unit_v_m"]*complex(*g[key][y][x]) for a, g in zip(coeff, grids))
            return [z.real, z.imag]

        combined = {k: [[sample(k, y, x) for x in range(shape[1])]
                        for y in range(shape[0])] for k in ("ex", "ey")}
        request = dict(task="screens", steps=steps, wavelength_nm=wavelength_nm, n=n,
                       dx_nm=dx_nm, dy_nm=dy_nm, field_unit_v_m=1, **combined)
        output = kernel(request)["result"]
        ports.append(dict(request=request, output=output,
                          power_W=output["diagnostics"]["incident"]["forward_W"]))
    total = fsum(a["image_W"] for a in reports)
    balance = fsum(p["power_W"] for p in ports)-total
    if not isfinite(balance):
        raise ArithmeticError("unresolved coupler balance")
    return dict(report, status="propagated", image_W=total, balance_W=balance, ports=ports)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
