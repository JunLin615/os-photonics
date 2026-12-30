"""Portable shell transfer against full rotation. #1110 comment 8226338872."""
import json
import sys
import numpy as np
from os_photonics.shell_table import read, export
from os_photonics.vector_shell import solve, replay
from os_photonics.shell_profile import perturbation
from vector_shell import BASE, N, FINE, COARSE, values
from graded_spatial import CAP, SHIFT
from shell_rotation import difference


def model(label, contrast, angle, grid, expansion=None):
    terms = [(1, angle, 1), (3, angle-40, .8j)] if label == "A" else [
        (1, angle, 1), (1, angle+90, label*1j)]
    return solve(**BASE, **grid, irradiance_W_m2=1000, expansion=expansion,
                 shell_index=lambda p: N+contrast*perturbation(p, terms))


def study(label, emit):
    series = model(label, .003, 17, FINE, 4)["series"]
    table = export(series=series, source=f"synthetic winding case {label}, reference angle 17 deg",
                   contrasts=[.003, .004, .007], nominal=.003)
    table = json.loads(json.dumps(table, allow_nan=False))
    table["checks"] = []
    table["reference_profile"] = dict(core=[N.real, N.imag], ramp="max(0,2r/R-1)",
                                      grid=FINE, baseline_deg=17, case=label)
    for angle in (-36, 83, 44):
        for d in table["contrasts"]:
            request = dict(table=table, contrast=d, angle_deg=angle-17)
            result = read(**request)
            a = {k: np.asarray(v) for k, v in result.items()}
            a.update(axial_N=a["force_N"][2], torque_Nm=a["torque_vector_Nm"][2])
            b = replay(series=series, scale=d/.003, angle_deg=angle-17)
            receiver = difference(a, b)
            coarse, ref = (model(label, d, angle, g) for g in (COARSE, FINE))
            shift = difference(coarse, ref)
            resolved = np.all(shift <= SHIFT) and all(
                abs(v["heat_W"]-v["net_W"]) <= SHIFT[2] for v in (coarse, ref))
            error = difference(a, ref)
            energy = abs(a["net_W"]-ref["heat_W"])
            axis = values(ref)
            ok = (resolved and np.all(receiver <= SHIFT) and np.all(error <= CAP)
                  and np.all(abs(values(a)-axis) <= .05*abs(axis))
                  and np.all(np.minimum(abs(values(a)[:2]), abs(axis[:2])) > SHIFT[:2])
                  and energy <= SHIFT[2])
            field = a["channels_nm"]@np.array([1, 1j])
            target = np.stack([ref["radiation"][k] for k in ("U_nm", "V_nm")], axis=1)
            m = np.concatenate([np.arange(-l, l+1) for l in range(1, FINE["order"]+1)])
            masks = [np.ones(len(m), bool)]
            if label != "A":
                masks.extend(m == 1+label*k for k in (1, 2, 3))
            rel = [np.linalg.norm((field-target)[u])/np.linalg.norm(target[u]) for u in masks]
            other = a["m"] != 1
            mode_rel = abs(a["power_W"][other]-ref["power_W"][other]).sum()/ref["power_W"][other].sum()
            check = dict(case=label, angle=angle, d=d, resolved=bool(resolved),
                                  passed=bool(ok and max(rel) <= 1e-5 and mode_rel <= .05),
                                  relative=rel, other_relative=mode_rel, receiver=receiver.tolist(),
                                  shift=shift.tolist(), error=error.tolist(), energy_W=energy)
            table["checks"].append(check)
            if not emit:
                print(json.dumps(check, allow_nan=False), flush=True)
    if emit:
        print(json.dumps(dict(table=table, contrast=.003, angle_deg=-53), allow_nan=False))


if __name__ == "__main__":
    emit = sys.argv[1:] == ["--export"]
    for label in ([-1] if emit else [-1, 1, "A"]):
        study(label, emit)
