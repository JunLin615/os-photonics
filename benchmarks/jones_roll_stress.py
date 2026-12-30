"""Stress surfaces and uniform-grid force bias. #1110 comment 8238417727."""
import json
from itertools import product
import numpy as np
from os_photonics.vacuum_stress import integrate
from jones_roll_transfer import (NEW, VIEWS, session, material, background, voxel,
                                 reference, phase_bounds, SHIFT, CAP)


def uniform(p):
    return np.full(p.shape[:-1], NEW["core"])


def surfaces(data, x):
    axis = data["direction"]
    radius = NEW["radius_nm"]
    result = []
    for scale, count in ((1.6, 32), (2.2, 40)):
        rows = []
        for q in (1, 1j, -1, -1j):
            p = data["plus"]+q*data["minus"]
            moments = [dict(center_nm=r, moment_nm3=np.column_stack([v.real, v.imag]))
                       for r, v in zip(data["points"], p)]
            out = integrate(source="synthetic", wavelength_nm=NEW["wavelength_nm"],
                            irradiance_W_m2=1000, surface_nm=scale*radius, object_nm=radius,
                            counter=[q.real, q.imag], counter_jones=[[0, 0], [1, 0]],
                            nodes=count, moments=moments, direction=axis, polarization=x)
            rows.append([out["longitudinal_N"], axis@out["torque_Nm"], out["absorption_nm2"]*1e-15])
        result.append(rows)
    return np.array(result)


def readings(worker):
    for axis, x, _ in VIEWS:
        grids = []
        for profile in (uniform, background, material):
            data = {}
            raw, _ = voxel(worker, 6, axis, x, 4, -21, radius=NEW["radius_nm"],
                           wavelength=NEW["wavelength_nm"], material=profile, fields=data)
            stress = surfaces(data, x/np.linalg.norm(x))
            grids.append((raw, stress))
        yield axis, grids


def trial(data, refs, gap):
    for axis, grids in data:
        for phi, width in product((np.pi/2, 0, np.pi, -np.pi/2, np.pi/4), (.04, .4)):
            low, ref = [phase_bounds(row, phi, width) for row in refs]
            windows = []
            for raw, stress in grids:
                direct = np.array([phase_bounds(row, phi, width) for row in raw])
                surface = np.array([phase_bounds(row, phi, width) for row in stress])
                windows.append((direct, surface))
            matched = []
            for kind in (0, 1):
                adjusted = grids[2][kind].copy()
                adjusted[:, :, 0] -= grids[0][kind][:, :, 0]
                matched.append(np.array([phase_bounds(row, phi, width) for row in adjusted]))
            for name, (direct, surface) in zip(("uniform", "background", "full", "subtract"),
                                                windows+[matched]):
                pred = direct[-1]
                error = pred-ref
                internal = np.ptp(direct, axis=0).max(axis=0)
                internal[:3] = np.ptp(np.vstack([direct[:, :, :3], surface]), axis=0).max(axis=0)
                shift = np.maximum(internal, abs(low-ref).max(axis=0))
                resolved = (shift <= SHIFT) & (gap <= SHIFT[2])

                def sign(a):
                    return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

                record = dict(axis=axis, method=name, center_rad=phi, half_width_rad=width,
                              keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                              direct=direct.tolist(), surface=surface.tolist(),
                              internal=internal.tolist(), pred=pred.tolist(),
                              pred_sign=np.where(internal <= SHIFT, sign(pred), 0).tolist())
                if name in ("full", "subtract"):
                    passed = resolved & np.all((abs(error) <= CAP) &
                                               (abs(error) <= .05*abs(ref)), axis=0)
                    record.update(ref=ref.tolist(), ref_sign=sign(ref).tolist(),
                                  pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                                  shift=shift.tolist(), resolved=resolved.tolist(),
                                  residual=error.tolist(), passed=passed.tolist(), heat_gap_W=float(gap))
                yield record


if __name__ == "__main__":
    with session() as worker:
        for item in trial(readings(worker), *reference(NEW, material, start=1)):
            print(json.dumps(item, allow_nan=False), flush=True)
