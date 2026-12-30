"""Resolve temperature variations across one optical layer."""
from functools import lru_cache
import numpy as np
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_coating import guided_coating
from guided_cap import CAP, LAYER, F0, L, A, RATIOS, problem


@lru_cache(None)
def field(hz, fine):
    order, size, slices = (384, 24, 32) if fine else (256, 16, 64)
    u, w = np.polynomial.legendre.leggauss(size)
    xy = np.stack(np.meshgrid(*[L*(lo+(hi-lo)*(u+1)/2) for lo, hi in A]), axis=-1).reshape(-1, 2)
    data = problem(hz, order, None, sample_xy_m=xy.tolist(), thermal_cap=dict(CAP, slices=slices))
    data["heat_W"] *= .048 if hz else .06
    data["force_N"] *= .048 if hz else .06
    result = guided_patch(**data)
    profile = np.array(result["coating_slices_K"])
    np.testing.assert_allclose(profile.mean(axis=0), result["coating_mean_K"], atol=1e-10, rtol=0.)
    return profile, np.array(result["joint"]), np.outer(w, w).ravel()/4


def response(hz, count, fine=False):
    def average(profile):
        return profile.reshape(count, -1, profile.shape[1]).mean(axis=1)
    dc, path, weights = field(0., fine)
    ac, motion, _ = field(hz, fine)
    layers = [dict(LAYER, thickness_nm=101./count)]*count
    result = guided_coating(wavelength_nm=633., substrate_n=1.52, layers=layers,
                            reference_K=300., valid_K=[290., 310.], weights=weights,
                            temperature_K=300+average(dc.real), temperature_peak_K=average(ac),
                            opd_m=path.real, opd_peak_m=motion)
    return np.array([result[s]["total"] for s in ("positive", "negative")])


def check():
    for ratio in RATIOS:
        hz = ratio*F0
        ref = response(hz, 32)
        changes = [response(hz, 64)-ref, response(hz, 32, True)-ref]
        ok = (abs(np.asarray(changes)) <= .005*abs(ref)+1e-9).all(axis=0)
        errors = np.array([response(hz, n)-ref for n in (1, 2, 4, 8, 16)])
        print(ratio, "reference", ref, "changes", changes, "errors", errors, flush=True)
        yield np.vstack((ok, ok & (abs(errors) <= .01*abs(ref)+1e-9)))


if __name__ == "__main__":
    print("counts", np.array(list(check())).sum(axis=0))
