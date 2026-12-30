"""Spectral propagation of one TE or TM slab mode between matched planes."""
import json
from math import cos, exp, isfinite, sin, ulp
import sys

from . import solve as kernel


def solve(*, wavelengths_nm, thickness_nm, n_core, n_clad, polarization,
          order, length_nm, alpha_power_m_inv=0):
    """Compute reciprocal through factors, including optional empirical loss."""
    if any(type(x) not in (float, int) or not isfinite(x) or x < 0
           for x in (length_nm, alpha_power_m_inv)):
        raise ValueError("require finite nonnegative length and power loss coefficient")
    request = dict(task="dispersion", wavelengths_nm=wavelengths_nm, thickness_nm=thickness_nm,
                   n_core=n_core, n_clad=n_clad, polarization=polarization, order=order)
    model = kernel(request)["result"]
    resolved = 0
    for row in model["samples"]:
        row.update(phase_rad=None, group_delay_fs=None, through=None)
        if row["status"] != "guided":
            continue
        phase = row["beta_rad_m"]*(length_nm*1e-9)
        amplitude = exp(-alpha_power_m_inv*(length_nm*1e-9)/2)
        delay = None if row["n_group"] is None else row["n_group"]*length_nm/299.792458
        if (not isfinite(phase) or ulp(phase) >= 1 or amplitude == 0
                or (delay is not None and not isfinite(delay))):
            row.update(status="unresolved", reason="unresolved propagation scale")
            continue
        row.update(phase_rad=phase, group_delay_fs=delay,
                   through=[amplitude*cos(phase), amplitude*sin(phase)])
        resolved += 1
    status = "solved" if resolved == len(model["samples"]) else "partial" if resolved else "unavailable"
    return dict(model, status=status, length_nm=length_nm, alpha_power_m_inv=alpha_power_m_inv)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
