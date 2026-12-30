"""Replace a whole grouped discrete band and retain its computed complement."""
import numpy as np
from os_photonics.guided_subspace import refine_subspace
from os_photonics.guided_band import continuous_band, replace_band
from guided_group import DRIVES, solve_mesh
from guided_patch import F0, A, B, problem
from guided_tail import differential

HOLD = [F0*r for r in (.89, 1.68, 1.80, 2.11, 2.34, 2.88, 3.12)]
BAND = [(0,0,0), (1,0,0), (0,1,0), (1,1,0), (2,0,0), (0,2,0), (0,0,1)]


def analytical(hz):
    args = problem(hz, 0, B)
    x, y, _ = args["size_m"]
    k = np.array(BAND)[:, :2]*np.pi/[x, y]
    def moments(rect):
        a, b = np.asarray(rect).T
        return (np.cos(k*(a+b)/2)*np.sinc(k*(b-a)/(2*np.pi))).prod(axis=1)
    pump = moments(args.pop("pump_m"))
    probe = moments(args.pop("probe_m"))-moments(problem(hz, 0, A)["probe_m"])
    power = pump*args.pop("heat_W")
    force = pump*args.pop("force_N")
    args.pop("orders")
    return continuous_band(**args, modes=BAND, power_W=power.tolist(), force_N=force.tolist(),
                           readout=probe.tolist())


def study():
    drives = DRIVES+HOLD
    grids = [solve_mesh(n, depth, drives) for n, depth in ((12, 16), (6, 16), (12, 8), (6, 8))]
    for hz, (f, x, z, both) in zip(drives, zip(*grids)):
        ext = refine_subspace(fine=f, coarse_xy=x, coarse_z=z, coarse_both=both)
        r = replace_band(analytical=analytical(hz), fine=f, coarse_xy=x, coarse_z=z,
                         coarse_both=both, min_cosine=.85)
        values = np.array([f[1], r["analytical_m"], r["fine_m"], r["extrapolated_m"], ext["projected"]])
        ref, tail = differential(hz, 256)
        errors = np.column_stack([values, values.sum(axis=1)])-ref
        print(hz, "errors raw, band, fine rest, extrapolated rest, projected", errors, "tail", tail)
        yield abs(errors)+tail <= .05*np.maximum(abs(ref)-tail, 0.)+1e-22


if __name__ == "__main__":
    flags = np.array(list(study())).reshape(2, 7, 5, 3)
    print("counts", flags.sum(axis=1), "joint passes", flags.all(axis=3).sum(axis=1))
