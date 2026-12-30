"""Restore a coherent zero-winding background. #1110 comment 8238509293."""
from itertools import product
import json
import numpy as np
from os_photonics.green_jones import basis, illuminate, axial_flux
from os_photonics.vector_shell import surface_stress
from jones_sectoral import harmonic, WEIGHTS
from jones_roll_modes import (NEW, VIEWS, session, solve, reference, material, phase_bounds,
                              radiation, SHIFT, CAP, KEYS)
from jones_roll_transfer import background


def baseline(n):
    zero = harmonic(0)
    channels = basis(**NEW, harmonics={0: lambda r, u: WEIGHTS[0]*zero(r, u)},
                     order=n, radial=2*n-2, polar=2*n-4, degrees=2)
    return [illuminate(channels=channels, degree=2, forward=[1, 0],
                       reverse=[0, q])["radiation"] for q in (1, 1j, -1, -1j)]


def readings(fields):
    rows = []
    for field in fields:
        report = axial_flux(radiation=field)
        values = [[report[k] for k in KEYS]]
        for scale, count in ((1.6, 24), (2.2, 28)):
            out = surface_stress(radiation=field, surface_nm=scale*NEW["radius_nm"],
                                 polar=count, azimuth=2*count+1, energy=True)
            values.append([out["force_N"][2], out["torque_vector_Nm"][2],
                           out["net_W"], report["other_W"]])
        rows.append(values)
    return np.array(rows).swapaxes(0, 1)


def compare(data):
    results = [{"coherent": [], "observable": []} for _ in data]
    for settings in ((17, 26, 53), (19, 30, 61)):
        base = baseline(settings[0])
        exact = readings(base)
        for case, (full, bg) in zip(results, data):
            np.testing.assert_array_equal(full[1], bg[1])
            a, b = [list(radiation(points, dipoles, settings)) for _, points, dipoles in (full, bg)]
            fields = [dict(z, **{k: z[k]+(p[k]-q[k]) for k in ("U_nm", "V_nm")})
                      for z, p, q in zip(base, a, b)]
            case["coherent"].append(readings(fields))
            case["observable"].append(exact+(readings(a)-readings(b)))
    return results


def trial(results, refs, gap):
    for (axis, x, _), cases in zip(VIEWS, results):
        for phi, width in product((np.pi/2, 0, np.pi, -np.pi/2, np.pi/4), (.04, .4)):
            low, ref = [phase_bounds(a, phi, width) for a in refs]
            for name, levels in cases.items():
                limits = np.array([phase_bounds(row, phi, width) for grid in levels for row in grid])
                pred = limits[-1]
                shift = np.maximum(abs(low-ref), np.ptp(limits, axis=0)).max(axis=0)
                resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
                error = pred-ref
                passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)

                def sign(a):
                    return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

                yield dict(method=name, axis=axis, transverse=x, radius_nm=NEW["radius_nm"],
                           wavelength_nm=NEW["wavelength_nm"], center_rad=phi, half_width_rad=width,
                           keys=KEYS, limits=limits.tolist(), shift=shift.tolist(),
                           resolved=resolved.tolist(), heat_gap_W=float(gap),
                           ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                           passed=passed.tolist(), ref_sign=sign(ref).tolist(),
                           pred_sign=np.where(resolved, sign(pred), 0).tolist())


if __name__ == "__main__":
    with session() as worker:
        pairs = [[solve(worker, axis, x, profile) for profile in (material, background)]
                 for axis, x, _ in VIEWS]
    for row in trial(compare(pairs), *reference(NEW, material, start=1)):
        print(json.dumps(row, allow_nan=False))
