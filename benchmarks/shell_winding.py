"""Single-signed angular momentum ladder. #1110 comment 8226204743."""
import json
import numpy as np
from os_photonics import session
from os_photonics.shell_profile import perturbation
from os_photonics.vector_shell import solve
from angular_shell import M
from shell_probe import geometries
from shell_interference import trial
from graded_contrast import uniform
from vector_shell import BASE, COARSE, FINE, N


def ladder(sign, terms, grid):
    def solution(d, expansion=None):
        return solve(**BASE, **grid, irradiance_W_m2=1000, expansion=expansion,
                     shell_index=lambda p: N+d*perturbation(p, terms))

    m = np.concatenate([np.arange(-j, j+1) for j in range(1, grid["order"]+1)])
    base = solution(0.)
    carrier = base["power_W"][base["m"] == 1].item()
    powers, records = [], []
    for d in (.003, .006):
        full, expanded = solution(d), solution(d, 4)
        rel = []
        for k in range(1, 5):
            pair = np.vstack([expanded[key][k] for key in ("U_terms_nm", "V_terms_nm")])
            rel.append(np.linalg.norm(pair[:, m != 1+sign*k])/np.linalg.norm(pair))
        p = full["power_W"]
        offset = sign*(full["m"]-1)
        forbidden = p[offset < 0].sum()
        change = p[offset == 0].item()-carrier
        powers.append([p[offset == k].item() for k in (1, 2, 3)])
        records.append(dict(d=d, forbidden_W=forbidden, carrier_delta_W=change, off_order=rel,
                            allowed_W=powers[-1], expansion_l1_W=abs(p-expanded["power_W"]).sum(),
                            passed=bool(forbidden <= 1e-27 and abs(change) <= 1e-24
                                        and max(rel) <= 1e-7)))
    ratio = np.array(powers[1])/powers[0]
    ok = np.all(abs(ratio/[4, 16, 64]-1) <= .001)
    return dict(records=records, ratio=ratio.tolist(), carrier_W=carrier,
                passed=bool(ok and all(row["passed"] for row in records)))


def study(worker, sources, bg, sign):
    terms = [(1, 17, 1), (1, 107, sign*1j)]
    checks = [ladder(sign, terms, grid) for grid in (COARSE, FINE)]
    for row in trial(worker, sources, bg, sign, terms, contrasts=(.003, .006)):
        for values in row["rows"].values():
            p = np.array(values["mode_W"])
            forbidden = p[sign*(M-1) < 0].sum()
            change = p[M == 1].item()-checks[1]["carrier_W"]
            values.update(forbidden_W=forbidden, carrier_delta_W=change,
                          selection=bool(values["resolved"] and all(c["passed"] for c in checks)
                                         and forbidden <= 1e-24 and abs(change) <= 1e-18))
        yield dict(**row, ladder=checks)


if __name__ == "__main__":
    with session() as worker:
        bg = {i: uniform(worker, i) for i in (12, 20)}
        sources = list(geometries(worker))
        for sign in (-1, 1):
            for case in study(worker, sources, bg, sign):
                print(json.dumps(case, allow_nan=False), flush=True)
