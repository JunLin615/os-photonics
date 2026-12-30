"""Conditional inverse trial at fixed DC with a force nuisance per frequency."""
import numpy as np
from os_photonics.guided_depth import depth_intervals
from os_photonics.guided_projection import projected_return
from guided_volume import fractions, CAP, A, LAYER, F0, problem


def fields(p, force, count, fine=False, grid=None):
    cutoff, size = grid or ((128, 16) if fine else (64, 12))
    output = []
    for ratio, g in zip((.95, 1.75, 3.03)[:count], force):
        cap = dict(CAP, slices=8, source_fractions=[.125]*8)
        patch = problem(F0*ratio, cutoff, A, thermal_cap=cap)
        load = patch.pop("force_N")
        patch.pop("heat_W")
        probe = patch.pop("probe_m")
        r = projected_return(
            patch=patch, probe_m=probe, quadrature=size, bath_K=300.,
            heat_W=(np.array([.040, .032 if sum(p) else 0.])*fractions(1).sum()).tolist(),
            peak_fractions=np.asarray(p).tolist() if sum(p) else None,
            force_N=[.06*load, float(.048*g*load)],
            coating=dict(wavelength_nm=633., substrate_n=1.52, reference_K=300., valid_K=[290., 310.],
                         layers=[dict(LAYER, thickness_nm=101./8)]*8))
        output.extend(r["corrected"][sign]["total"] for sign in ("positive", "negative"))
    return np.array(output)


def study():
    h = np.array([fields(p, [0.]*3, 3) for p in np.eye(8)]).T
    f = np.array([fields(np.zeros(8), g, 3) for g in np.eye(3)]).T
    g = np.array([.97, 1.04, .99])
    for front in (.15, .10, .125):
        p = np.array([front]*4+[.25-front]*4)
        y = fields(p, g, 3)
        np.testing.assert_allclose(y, h @ p+f @ g, atol=1e-16, rtol=0.)
        for error in (1e-9, 2e-8):
            for m in (1, 2, 6):
                k = (m+1)//2
                r = depth_intervals(source="synthetic", observed=y[:m], heat=h[:m], force=f[:m, :k],
                                    force_ranges=[[.95, 1.05]]*k, upper=[.15625]*8, error=[error]*m)
                assert r["status"] == "bounded"
                passed = []
                for name, truth, gate in (("outer_half", sum(p[:4]), .1),
                                          ("depth", p @ ((np.arange(8)+.5)/8), .05)):
                    a, b = r[name]["interval"]
                    assert a-1e-9 <= truth <= b+1e-9
                    passed.append(b-a <= gate)
                    changes = []
                    for witness in r[name]["witnesses"]:
                        v = np.clip(witness["fractions"], 0., .15625)
                        v /= v.sum()
                        drives = witness["drives"]
                        coarse = fields(v, drives, k)[:m]
                        fine = fields(v, drives, k, True)[:m]
                        def norm(x):
                            return max(abs(x.real).max(), abs(x.imag).max())
                        assert norm(coarse-y[:m]) <= error+1e-14
                        changes.append((float(norm(fine-coarse)), float(norm(fine-y[:m]))))
                    print(front, error, m, name, a, b, changes, flush=True)
                yield passed


if __name__ == "__main__":
    print("counts", np.array(list(study())).reshape(3, 2, 3, 2).sum(axis=0))
