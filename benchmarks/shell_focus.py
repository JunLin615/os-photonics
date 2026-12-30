"""Synthetic coherent pupil comparison, #1110 comment 8225035675."""
import numpy as np
from os_photonics import solve
from os_photonics.shell_beams import cone
from os_photonics.vector_shell import solve as shell, surface_stress
from vector_shell import COARSE, FINE, material, N

LIGHT = dict(wavelength_nm=532, na=.8, power_W=.001)
CAP = np.array([1e-12, 1e-12]+[1e-20]*3+[1e-27]*3)


def values(row):
    return np.r_[row["heat_W"], row["power_W"].sum(), row["force_N"], row["torque_vector_Nm"]]


def trial(radius, basis, j):
    charge = (1 if basis == "radial" else -1) if j else 0
    focus = [25, -12, 40] if j else [0]*3
    rows = []
    for grid, r, a in [(COARSE, 8, 21), (FINE, 12, 33)]:
        source = cone(**LIGHT, basis=basis, charge=charge, focus_nm=focus, radial=r, azimuth=a)
        rows.append(shell(**grid, **source, radius_nm=radius, core=N,
                          shell_index=lambda p: material(p, .003 if j else 0, j)))
    low, high = rows
    stress = surface_stress(radiation=high["radiation"], surface_nm=2.2*radius,
                            polar=24, azimuth=49)
    delta = abs(values(high)-values(low))
    flux = abs(values(high)[2:]-np.r_[stress["force_N"], stress["torque_vector_Nm"]])
    gap = max(abs(row["net_W"]-row["heat_W"]) for row in rows)
    ok = (delta <= CAP).all() and (flux <= CAP[2:]).all() and gap <= 1e-12
    print(radius, basis, j, "W N Nm", values(high), "shift", delta, "stress", flux,
          "heat gap", gap, "resolved", ok, flush=True)
    if not j:
        ref = solve(dict(task="miefocus", **LIGHT, radius_nm=radius, n=[1.5, .01],
                         basis=basis, source="synthetic", max_order=12))["result"]
        target = np.array([ref["absorbed_W"], ref["scattered_W"]])
        error = abs(values(high)[:2]-target)
        print("Mie errors W", error, "pass", (error <= 1e-12) & (error <= 1e-5*target))


if __name__ == "__main__":
    for basis in ("radial", "azimuthal"):
        for radius in (60, 142.08):
            trial(radius, basis, 0)
        for j in (1, 3):
            trial(142.08, basis, j)
