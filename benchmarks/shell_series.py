"""Index-contrast truncation, #1110 comment 8225680351."""
import json
import numpy as np
from os_photonics.vector_shell import solve
from graded_spatial import SHIFT, CAP, score
from vector_shell import BASE, COARSE, FINE, OMEGA, R, N, ramp, values
from radial_reference import reference


def study(degree, j, d):
    def index(p):
        g = ramp(np.linalg.norm(p, axis=-1))**degree
        return N+d*g*((p[..., 0]+1j*p[..., 1])**j).real

    def pair(order):
        a, b = (solve(**BASE, **grid, irradiance_W_m2=1000, shell_index=index,
                      expansion=order) for grid in (COARSE, FINE))
        dp = np.abs(np.pad(a["power_W"], 2)-b["power_W"]).sum()
        shift = np.r_[values(b)-values(a), dp]
        gap = max(abs(v["net_W"]-v["heat_W"]) for v in (a, b))
        return b, shift, gap

    ref, shift, gap = pair(None)
    if not np.all(abs(shift) <= SHIFT) or gap > SHIFT[2]:
        raise ArithmeticError("unresolved full shell")
    other = ref["m"] != 1

    def flux(v):
        return np.r_[values(v), v["power_W"][other].sum()]

    target = flux(ref)
    if j == 0:
        radial = reference(532, R, d, order=16, mean=N+d*17/32)
        heat = radial["absorption"]*1e-15
        target[:3] = radial["force"], heat/OMEGA, heat
        if not np.all(abs(target[:3]-values(ref)) <= SHIFT[:3]):
            raise ArithmeticError("radial benchmark disagrees")
    for order in (1, 2, 3):
        out, delta, balance = pair(order)
        err = abs(out["power_W"]-ref["power_W"])
        row = score(flux(out), delta, out["power_W"].tolist(), out["heat_W"], target)
        rel = err[other].sum()/target[3] if j else None
        row["joint"] = bool(row["joint"] and err.sum() <= CAP[3] and
                            (not j or rel <= .05))
        yield dict(degree=degree, j=j, d=d, order=order, reference=target.tolist(),
                   reference_shift=shift.tolist(), reference_gap_W=gap,
                   heat_gap_W=balance, mode_l1_W=err.sum(), other_relative_l1=rel,
                   last_relative=out["last_term_relative"], **row)


if __name__ == "__main__":
    for degree, j in ((1, 0), (1, 3), (2, 3), (2, 2)):
        for d in (-.003, .003):
            for record in study(degree, j, d):
                print(json.dumps(record, allow_nan=False), flush=True)
