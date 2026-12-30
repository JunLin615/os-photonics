"""Cylindrical versus spherical radiation of the same voxels. #1110 comment 8238468813."""
from itertools import product
import json
import numpy as np
from os_photonics.dipole_modes import project
from os_photonics.green_jones import axial_flux
from jones_roll_transfer import (NEW, VIEWS, voxel, session, reference, material,
                                 SHIFT, CAP, phase_bounds)

LEVELS = [(14, 22, 45), (18, 28, 57)]
KEYS = ["axial_N", "torque_Nm", "net_W", "other_W"]


def solve(worker, axis, x, profile):
    data = {}
    raw, _ = voxel(worker, 6, axis, x, 4, -21, radius=NEW["radius_nm"],
                   wavelength=NEW["wavelength_nm"], material=profile, fields=data)
    z = axis/np.linalg.norm(axis)
    u = x/np.linalg.norm(x)
    frame = np.stack([u, np.cross(z, u), z])
    return raw, data["points"]@frame.T, np.array([data["plus"], data["minus"]])@frame.T


def radiation(points, moments, settings):
    order, polar, azimuth = settings
    phase = np.array([1, 1j, -1, -1j])
    modes = project(points_nm=points, moments_nm3=moments, wavelength_nm=NEW["wavelength_nm"],
                    order=order, polar=polar, azimuth=azimuth)
    for q in phase:
        u, v = [a+q*b for a, b in (modes["U_nm"], modes["V_nm"])]
        waves = (np.array([[0, 0, 1], [0, 0, -1]]), np.array([[1, 0, 0], [0, q, 0]]))
        yield dict(NEW, order=order, waves=waves, U_nm=u, V_nm=v, counter=0j, spin=1)


def flux(fields):
    rows = []
    for field in fields:
        report = axial_flux(radiation=field)
        rows.append([report[k] for k in KEYS])
    return rows


def trial(data, refs, gap):
    for (axis, x, _), (raw, points, moments) in zip(VIEWS, data):
        spherical = [flux(radiation(points, moments, settings)) for settings in LEVELS]
        for phi, width in product((np.pi/2, 0, np.pi, -np.pi/2, np.pi/4), (.04, .4)):
            low, ref = [phase_bounds(a, phi, width) for a in refs]
            limits = np.array([phase_bounds(a, phi, width) for a in (*raw, *spherical)])
            pred = limits[-1]
            shift = np.maximum(abs(low-ref), np.ptp(limits, axis=0)).max(axis=0)
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)

            def sign(a):
                return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

            yield dict(axis=axis, transverse=x, radius_nm=NEW["radius_nm"],
                       wavelength_nm=NEW["wavelength_nm"], center_rad=phi, half_width_rad=width,
                       keys=KEYS, limits=limits.tolist(), difference=(limits[2:]-limits[:2]).tolist(),
                       shift=shift.tolist(), resolved=resolved.tolist(), heat_gap_W=float(gap),
                       ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                       passed=passed.tolist(), ref_sign=sign(ref).tolist(),
                       pred_sign=np.where(resolved, sign(pred), 0).tolist())


if __name__ == "__main__":
    with session() as worker:
        data = [solve(worker, axis, x, material) for axis, x, _ in VIEWS]
    for row in trial(data, *reference(NEW, material, start=1)):
        print(json.dumps(row, allow_nan=False))
