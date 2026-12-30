"""Rotated profiles without another interior solve. #1110 comment 8226260236."""
import json
import numpy as np
from os_photonics.vector_shell import solve, replay, surface_stress
from os_photonics.shell_profile import perturbation
from vector_shell import BASE, COARSE, FINE, N, values
from graded_spatial import SHIFT, CAP


def model(sign, d, angle, grid, expansion=None):
    terms = [(1, angle, 1), (1, angle+90, sign*1j)]
    return solve(**BASE, **grid, irradiance_W_m2=1000, expansion=expansion,
                 shell_index=lambda p: N+d*perturbation(p, terms))


def difference(a, b):
    pad = (len(b["m"])-len(a["m"]))//2
    return np.array([np.max(abs(a["force_N"]-b["force_N"])),
                     np.max(abs(a["torque_vector_Nm"]-b["torque_vector_Nm"])),
                     abs(a["net_W"]-b["net_W"]),
                     abs(np.pad(a["power_W"], pad)-b["power_W"]).sum()])


def trial(sign):
    grids = [COARSE, FINE]
    models = [model(sign, .003, 17, grid, 4)["series"] for grid in grids]
    for d, angle in ((.004, -36.), (.007, 83.)):
        ref = [model(sign, d, angle, grid) for grid in grids]
        pred = [replay(series=series, scale=d/.003, angle_deg=angle-17) for series in models]
        a, b = pred[1], ref[1]
        shift = np.maximum(difference(*ref), difference(*pred))
        resolved = (np.all(shift <= SHIFT)
                    and all(abs(r["heat_W"]-r["net_W"]) <= SHIFT[2] for r in ref))
        error = difference(a, b)
        order = FINE["order"]
        m = np.concatenate([np.arange(-j, j+1) for j in range(1, order+1)])

        def field(row):
            return np.stack([row["radiation"][k] for k in ("U_nm", "V_nm")])

        x, y = field(a), field(b)
        relative = [np.linalg.norm(x[:, use]-y[:, use])/np.linalg.norm(y[:, use])
                    for use in [np.ones_like(m, bool)]+[m == 1+sign*k for k in (1, 2, 3)]]
        energy = abs(a["net_W"]-b["heat_W"])
        stress = surface_stress(radiation=a["radiation"], surface_nm=2.2*BASE["radius_nm"],
                                polar=24, azimuth=49)
        direct = replay(series=models[1], scale=d/.003, angle_deg=0)
        t = np.deg2rad(angle-17)
        c, s = np.cos(t), np.sin(t)
        rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        keys = ("force_N", "torque_vector_Nm")
        rotation = np.array([max(abs(rot@direct[k]-a[k])) for k in keys])
        surface = np.array([max(abs(stress[k]-a[k])) for k in keys])
        other = b["m"] != 1
        ratio = abs(a["power_W"][other]-b["power_W"][other]).sum()/b["power_W"][other].sum()
        axis = abs(values(a)-values(b)) <= .05*abs(values(b))
        sign_ok = (np.all(values(a)[:2]*values(b)[:2] > 0)
                   and np.all(np.minimum(abs(values(a)[:2]), abs(values(b)[:2])) > SHIFT[:2]))
        ok = (resolved and np.all(error <= CAP) and np.all(axis) and sign_ok and ratio <= .05
              and max(relative) <= 1e-5 and energy <= SHIFT[2] and np.all(rotation <= SHIFT[:2])
              and np.all(surface <= SHIFT[:2]))
        yield dict(sign=sign, d=d, angle_deg=angle, resolved=bool(resolved), passed=bool(ok),
                   shift=shift.tolist(), error=error.tolist(), relative=relative, thermal_W=energy,
                   rotation=rotation.tolist(), stress=surface.tolist(), other_relative=ratio,
                   force_N=a["force_N"].tolist(), torque_Nm=a["torque_vector_Nm"].tolist(),
                   net_W=a["net_W"], heat_W=b["heat_W"])


if __name__ == "__main__":
    for sign in (-1, 1):
        for row in trial(sign):
            print(json.dumps(row, allow_nan=False), flush=True)
