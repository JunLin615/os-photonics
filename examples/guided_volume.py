"""Predeclared synthetic 532 nm volume heating and 633 nm field return."""
from functools import lru_cache

import numpy as np
from os_photonics import solve
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_coating import guided_coating
from guided_cap import CAP, LAYER, F0, L, A, K, PUMP, problem


@lru_cache(None)
def fractions(count):
    run = solve(dict(task="filmports", incident_n=1, substrate_n=1.52, wavelength_nm=532.,
                     angle_deg=0, polarization="s", incident=[[1, 0], [0, 0]],
                     layers=[dict(n=[2.1, .08], thickness_nm=101./count)]*count))["result"]
    bins = np.array(run["layer_W_m"])
    # Independent sum of internal round trips and electric loss quadrature.
    n, k = 2.1+.08j, 2*np.pi/532.
    rear = (n-1.52)/(n+1.52)*np.exp(2j*k*n*101)
    incident = 2/(1+n)/(1+(1-n)/(1+n)*rear)
    t, w = np.polynomial.legendre.leggauss(12)
    z = 101*(np.arange(count)[:, None]+.5*(1+t))/count
    e = incident*(np.exp(1j*k*n*z)+rear*np.exp(-1j*k*n*z))
    integral = k*(n*n).imag*(abs(e)**2 @ w)*101/(2*count)
    assert np.max(abs(bins-integral)) <= 1e-10
    assert run["passive"] and abs(run["balance_error_W_m"]) <= 1e-10
    if count > 1:
        assert abs(bins.sum()-fractions(1).sum()) <= 1e-10
    return bins


@lru_cache(None)
def sample(hz, count, slices, cutoff, size):
    u, w = np.polynomial.legendre.leggauss(size)
    xy = np.stack(np.meshgrid(*[L*(a+(b-a)*(u+1)/2) for a, b in A]), axis=-1).reshape(-1, 2)
    cap = dict(CAP, slices=slices)
    if count:
        bins = fractions(count)
        cap["source_fractions"] = (bins/bins.sum()).tolist()
    data = problem(hz, cutoff, None, sample_xy_m=xy.tolist(), thermal_cap=cap)
    data["heat_W"] = float(fractions(1).sum())*(.032 if hz else .04)
    data["force_N"] *= .048 if hz else .06
    r = guided_patch(**data)
    return np.array(r["coating_slices_K"]), np.array(r["joint"]), np.outer(w, w).ravel()/4


def result(hz, count, slices=16, cutoff=128, size=16):
    dc, path, weights = sample(0., count, slices, cutoff, size)
    ac, motion, _ = sample(hz, count, slices, cutoff, size)
    r = guided_coating(wavelength_nm=633., substrate_n=1.52,
                       layers=[dict(LAYER, thickness_nm=101./slices)]*slices, reference_K=300.,
                       valid_K=[290., 310.], weights=weights, temperature_K=300+dc.real,
                       temperature_peak_K=ac, opd_m=path.real, opd_peak_m=motion)
    return np.array([[r[s][k] for k in ("total", "support", "coating")]
                     for s in ("positive", "negative")])


def study():
    area = L**2*np.prod([b-a for a, b in PUMP])
    upper = 300+.072*fractions(1).sum()/area*(L/K+1e-7+101e-9/1.5)
    print("A", fractions(1), "global K upper", upper)
    assert upper <= 310
    for ratio in (.95, 1.75, 3.03):
        hz = F0*ratio
        ref = result(hz, 32, 32)
        drift = result(hz, 64, 64, 192, 24)-ref
        ok = abs(drift) <= .005*abs(ref)+1e-9
        print(ratio, "reference total/support/coating", ref, "changes", drift, "resolved", ok)
        counts = []
        for n in (1, 4, 8, 16, 0):
            delta = result(hz, n)-ref
            print(n, "minus reference", delta)
            counts.append(ok & (abs(delta) <= .01*abs(ref)+1e-9))
        yield np.array(counts)


if __name__ == "__main__":
    print("counts", np.array(list(study())).sum(axis=(0, 2)))
