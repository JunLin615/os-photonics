"""Audit the oblique holdout with a higher truncation. #1110 comment 8235805680."""
import json
import sys
import numpy as np
from os_photonics.vector_shell import solve, surface_stress
from jones_odd_voxel import N, polar_index, PHASE, values
from jones_paired_voxel import SHIFT, CAP, phase_bounds


def audit():
    data, stress, gap = [], [], []
    for phi in PHASE:
        waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
        result = solve(radius_nm=178, wavelength_nm=473, core=N, shell_index=polar_index,
                       irradiance_W_m2=1000, waves=waves, order=17, radial=18, polar=30, azimuth=61)
        data.append(values(result))
        gap.append(abs(result["heat_W"]-result["net_W"]))
        traction = surface_stress(radiation=result["radiation"], surface_nm=2.4*178,
                                  polar=32, azimuth=65, energy=True)
        stress.append([traction["force_N"][2], traction["torque_vector_Nm"][2], traction["net_W"]])
    return data, stress, max(gap)


def compare(rows):
    if len(rows) != 144 or any((r["radius_nm"], r["wavelength_nm"], r["gradient"]) != (178, 473, .75)
                               for r in rows):
        raise ValueError("expected all 144 oblique holdout rows")
    samples, stress, gap = audit()
    for row in rows:
        arc = row["center_rad"], row["half_width_rad"]
        ref = phase_bounds(samples, *arc)
        change = np.max(abs(ref-row["ref"]), axis=0)
        traction = np.max(abs(phase_bounds(stress, *arc)-ref[:, :3]), axis=0)
        shift = np.maximum(row["shift"], change)
        shift[:3] = np.maximum(shift[:3], traction)
        resolved = (shift <= SHIFT) & (max(gap, row["heat_gap_W"]) <= SHIFT[2])
        error = row["pred"]-ref
        passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)
        signs = np.where(ref[0] > SHIFT, 1, np.where(ref[1] < -SHIFT, -1, 0))
        yield dict(row, prior_passed=row["passed"], prior_ref=row["ref"], ref=ref.tolist(),
                   ref_sign=signs.tolist(), residual=error.tolist(), passed=passed.tolist(),
                   pred_sign=np.where(resolved, row["pred_sign"], 0).tolist(), resolved=resolved.tolist(),
                   refinement=change.tolist(), stress_error=traction.tolist(),
                   shift=shift.tolist(), heat_gap_W=max(gap, row["heat_gap_W"]))


if __name__ == "__main__":
    for record in compare(list(map(json.loads, sys.stdin))):
        print(json.dumps(record, allow_nan=False))
