"""Repeated-frame pixelcal residuals with shared calibration maps."""
from math import hypot, sqrt, isfinite


def _append(triangle, row):
    # Givens rotations append a row to a small triangular least-squares system.
    for i, pivot in enumerate(triangle):
        if row[i] == 0:
            continue
        length = hypot(pivot[i], row[i])
        c, s = pivot[i]/length, row[i]/length
        for k in range(i, len(row)):
            a, b = pivot[k], row[k]
            pivot[k], row[k] = c*a+s*b, c*b-s*a


def joint(comparison, calibration, observations, decisions, limit):
    """Profile two local and one global unit-normal calibration perturbations."""
    if type(limit) not in (int, float) or not isfinite(limit) or limit < 0:
        raise ValueError("expected a finite nonnegative joint chi2 limit")
    if any(d["status"] == "unresolved" for d in decisions):
        return dict(status="unresolved", max_chi2=limit, chi2=None)
    frames = {row["id"]: row for row in comparison["frames"]}
    raw = {obs["id"]: obs["raw_DN"] for obs in observations}
    area = comparison["active_area_m2"]
    total = [[1.,0.], [0.,0.]]
    ny, nx = comparison["shape"]
    for j in range(ny):
        for i in range(nx):
            dark = calibration["dark_DN"][j][i]
            span = calibration["flat_DN"][j][i]-dark
            factor = calibration["flat_W_m2"]*area/span
            local = [[1.,0.,0.,0.], [0.,1.,0.,0.], [0.]*4, [0.]*4]
            for item in decisions:
                name = item["id"]
                signal = raw[name][j][i]-dark
                ratio = signal/span
                sample = frames[name]["pixels"][j][i]
                sigma = hypot(calibration["read_sigma_DN"][j][i],
                              sqrt(max(0.,signal)/calibration["electrons_per_DN"][j][i]))
                _append(local, [(ratio-1)*calibration["dark_sigma_DN"][j][i]/sigma,
                                -ratio*calibration["flat_sigma_DN"][j][i]/sigma,
                                sample["common_loading_W"]/factor/sigma,
                                sample["residual_W"]/factor/sigma])
            # Eliminate the pixel-specific dark and flat means before pooling.
            for row in local[2:]:
                _append(total, row[2:])
    value = total[1][1]*total[1][1]
    if not isfinite(value):
        raise ArithmeticError("unresolved shared calibration score")
    return dict(status="pass" if value <= limit else "fail", max_chi2=limit, chi2=value,
                flat_standard_pull=total[0][1]/total[0][0], sample_count=ny*nx*len(decisions))
