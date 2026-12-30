"""Nonradial shell and phase uncertainty. #1110 comment 8232825694."""
import json
from itertools import product
import numpy as np
from os_photonics.green_jones import basis, illuminate, phase_bounds
from os_photonics.vector_shell import solve, surface_stress

SHIFT = np.array([1e-28, 1e-33, 1e-18, 1e-20])
CAP = np.array([3e-22, 1e-32, 3e-17, 1e-17])
R, N = 142.08, 1.5+.01j
BASE = dict(radius_nm=R, wavelength_nm=532, core=N, irradiance_W_m2=1000)
PHASE = [0, np.pi/2, np.pi, 3*np.pi/2, .37, 1.61]


def values(row):
    return [row["force_N"][2], row["torque_vector_Nm"][2], row["net_W"],
            row["power_W"][abs(row["m"]) != 1].sum()]


def samples(j, angle):
    c = .003*np.exp(-1j*j*np.deg2rad(angle))

    def index(p):
        return N+c*(2*np.linalg.norm(p, axis=-1)-1)*(p[..., 0]+1j*p[..., 1])**j

    def harmonic(r, u):
        return c*(2*r-1)*(r*np.sqrt(1-u*u))**j

    refs, estimates, closure = [], {1: [], 4: []}, []
    for i, order in enumerate((13, 15) if j == 3 else (10, 12)):
        polar = 22+4*i
        settings = dict(**BASE, order=order, polar=polar)
        channels = basis(**settings, degrees=4, radial=24+4*i, harmonics={j: harmonic})
        refs.append([])
        for degree in estimates:
            estimates[degree].extend([[], []])
        for phase in PHASE:
            y = np.exp(1j*phase)
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, y, 0]])
            ref = solve(**settings, shell_index=index, waves=waves, radial=14+2*i,
                        azimuth=2*polar+1)
            refs[-1].append(values(ref))
            closure.append(abs(ref["net_W"]-ref["heat_W"]))
            for degree, rows in estimates.items():
                out = illuminate(channels=channels, degree=degree, forward=[1, 0], reverse=[0, y])
                for k, (factor, count) in enumerate(((1.6, 24), (2.2, 28))):
                    out.update(surface_stress(radiation=out["radiation"], surface_nm=factor*R,
                                              polar=count, azimuth=2*count+1, energy=True))
                    rows[k-2].append(values(out))
    return np.array(refs), estimates, max(closure)


def compare(j, angle):
    refs, estimates, gap = samples(j, angle)
    for degree, rows in estimates.items():
        all_rows = np.concatenate([refs, rows])

        def bounds(center, width):
            return np.array([phase_bounds(r[:4], center, width) for r in all_rows])

        replay = np.maximum.reduce([abs(bounds(p, 0)[:, 0]-all_rows[:, k]).max(axis=0)
                                    for k, p in enumerate(PHASE[4:], 4)])
        for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
            a, ref, b, c, d, pred = bounds(center, width)
            shift = np.maximum.reduce([abs(x-y).max(axis=0) for x, y in
                                       ((a, ref), (b, c), (d, pred), (b, d), (c, pred))]+[replay])
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = abs(ref-pred)
            passed = resolved & np.all((error <= CAP) & (error <= .05*abs(ref)), axis=0)
            sign = np.where(np.minimum(pred[0], ref[0]) > SHIFT, 1,
                            np.where(np.maximum(pred[1], ref[1]) < -SHIFT, -1, 0))
            yield dict(j=j, orders=[13, 15] if j == 3 else [10, 12], angle_deg=angle, degree=degree, center_rad=center, width_rad=width,
                       keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=gap,
                       ref=ref.tolist(), predicted=pred.tolist(), error=error.tolist(),
                       replay=replay.tolist(), shift=shift.tolist(), resolved=resolved.tolist(),
                       passed=passed.tolist(), direction=np.where(resolved, sign, 0).tolist())


if __name__ == "__main__":
    for j, angle in ((1, 0), (2, 37), (3, -21)):
        for row in compare(j, angle):
            print(json.dumps(row, allow_nan=False), flush=True)
