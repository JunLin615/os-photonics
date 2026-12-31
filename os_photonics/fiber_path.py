"""Matched modal transfer in an open circular step-index fiber."""
import json
from math import cos, exp, isfinite, sin, ulp
import sys

from . import solve_iter


def solve(*, wavelengths_nm, radius_nm, n_core, n_clad, branch, length_nm,
          polarization_rad=0, alpha_power_m_inv=0):
    """Track by circular symmetry and radial order, with a fixed HE11 axis."""
    if branch not in ("HE11", "TE01", "TM01"):
        raise ValueError("choose HE11, TE01 or TM01")
    if branch != "HE11" and polarization_rad != 0:
        raise ValueError("only HE11 accepts a polarization angle")
    if (not isinstance(wavelengths_nm, list) or not wavelengths_nm
            or any(type(x) not in (float, int) or not isfinite(x)
                   for x in [radius_nm, length_nm, polarization_rad, alpha_power_m_inv, *wavelengths_nm])
            or min(radius_nm, min(wavelengths_nm)) <= 0 or min(length_nm, alpha_power_m_inv) < 0
            or len(set(wavelengths_nm)) != len(wavelengths_nm)):
        raise ValueError("require distinct positive wavelengths, positive radius and nonnegative length and loss")
    guide = dict(radius_nm=radius_nm, n_core=n_core, n_clad=n_clad)
    request = dict(guide, task="fiberhigher")
    if branch == "HE11":
        request.update(task="fiberhe", polarization_rad=polarization_rad)
    rows = []
    amplitude = exp(-alpha_power_m_inv*(length_nm*1e-9)/2)
    for result in solve_iter(dict(request, wavelength_nm=w) for w in wavelengths_nm):
        row = dict(wavelength_nm=wavelengths_nm[result["line"]-1], through=None)
        rows.append(row)
        if not result["ok"]:
            row.update(status="solver_error", error=result["error"])
            continue
        data = result["data"]["result"]
        row.update(V=data["V"], n_core=data["n_core"], n_clad=data["n_clad"])
        if branch == "HE11":
            mode = data
            row.update(dispersion=data["dispersion"],
                       below_first_higher_cutoff=data["below_first_higher_cutoff"])
        else:
            row.update(margin_V=data["margin_V"], cutoff_radius_nm=data["cutoff_radius_nm"])
            if data["status"] != "higher_modes_guided":
                row.update(status=data["status"])
                continue
            mode = next(m for m in data["modes"] if m["name"] == branch)
        row.update(mode={k: mode[k] for k in ("n_eff", "beta_rad_per_nm", "power_W",
                                               "decay_length_nm", "core_power_fraction", "diagnostics")})
        phase = mode["beta_rad_per_nm"]*length_nm
        if not isfinite(phase) or ulp(phase) >= 1 or amplitude == 0:
            row.update(status="unresolved_propagation")
            continue
        row.update(status="guided", phase_rad=phase, through=[amplitude*cos(phase), amplitude*sin(phase)])
    count = sum(r["through"] is not None for r in rows)
    return dict(status="solved" if count == len(rows) else "partial" if count else "unavailable",
                method="circular-step-index", branch=branch, guide=guide, power_unit="W",
                polarization_rad=polarization_rad if branch == "HE11" else None,
                phase="exp(-iwt)", length_nm=length_nm, alpha_power_m_inv=alpha_power_m_inv, samples=rows)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
