"""Test sensitivity to a shared interpolation and an off-segment model."""
import numpy as np

from guided_depth import fields
from os_photonics.guided_depth import depth_models


def trial():
    grids = [(64, 12), (96, 14), (128, 16)]
    h = np.array([[fields(p, [0.]*3, 3, grid=r) for p in np.eye(8)] for r in grids]).transpose(0, 2, 1)
    f = np.array([[fields(np.zeros(8), g, 3, grid=r) for g in np.eye(3)] for r in grids]).transpose(0, 2, 1)
    g = np.array([.97, 1.04, .99])

    def norm(x):
        return max(abs(x.real).max(), abs(x.imag).max())

    for error in (1e-9, 2e-8):
        for front in (.15, .10, .125):
            p = np.array([front]*4+[.25-front]*4)
            y = fields(p, g, 3, grid=grids[1])
            r = depth_models(source="synthetic", heat=h, force=f, observed=y, upper=[.15625]*8,
                             force_ranges=[[.95, 1.05]]*3, error=[error]*6)
            outputs = [*r["models"], r["finite_hull"], r["intersection"], r["independent"], r["shared"]]
            print(error, front, "model discrepancies", [float(norm(a @ p+b @ g-y)) for a,b in zip(h,f)])
            flags = []
            for j, out in enumerate(outputs):
                row = []
                if out["status"] == "bounded":
                    for key, truth, limit in (("outer_half", 4*front, .10),
                                              ("depth", p @ ((np.arange(8)+.5)/8), .05)):
                        a, b = out[key]["interval"]
                        covered = a-1e-8 <= truth <= b+1e-8
                        if j in (1, 3):
                            assert covered
                        row.extend([covered, b-a <= limit])
                        for v in out[key].get("witnesses", []):
                            x, u = v["fractions"], v["drives"]
                            if j < 3 or j == 4:
                                for k in ([j] if j < 3 else [0, 2]):
                                    assert norm(h[k] @ x+f[k] @ u-y) <= error+1e-14
                            else:
                                # Exact segment replay for this relaxed solution.
                                t = u[3] if j == 6 else 0.
                                ends = [h[k] @ x+f[k] @ u[:3] for k in (0, 2)]
                                d = norm(((1-t)*ends[0]+(1+t)*ends[1])/2-y)
                                print(j, key, "replay at t", t, d)
                        print(j, key, a, b)
                else:
                    print(j, out["status"])
                flags.append([out["status"] == "bounded", *(row or [False]*4)])
            yield flags


if __name__ == "__main__":
    print("counts", np.array(list(trial())).reshape(2, 3, 7, 5).sum(axis=1))
