"""Optical return for an absorbed sheet inside a thermally loaded film."""
from functools import lru_cache
import numpy as np
from os_photonics.guided_cap import cap_response
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_coating import guided_coating
from guided_cap import CAP, LAYER, RATIOS, F0, L, A, K, CV, problem


def control():
    nodes, w = np.polynomial.legendre.leggauss(12)
    h = CAP["thickness_m"]
    jump = .63*h
    def transfer(d, k, c):
        g = np.sqrt(lateral+1j*omega*c/k)
        if g == 0:
            return np.array([[1., d/k], [0., 1.]])
        sh, ch = np.sinh(g*d), np.cosh(g*d)
        return np.array([[ch, sh/(k*g)], [sh*k*g, ch]])
    def film(d):
        return transfer(d, 1.5, 1.7e6)
    for ratio in (0., *RATIOS):
        omega = 2*np.pi*ratio*F0
        for i, j in ((0, 0), (1, 1), (3, 2)):
            lateral = (np.pi/L)**2*(i*i+j*j)
            base = np.array([[1., 1e-7], [0., 1.]]) @ transfer(L, K, CV)[:, 1]
            # Unit discontinuity at the source, zero flux at the exposed face.
            state = base*(film(h-jump)[1, 1]/(film(h) @ base)[1])
            def temperature(d):
                u = film(d) @ state
                if d > jump:
                    u -= film(d-jump)[:, 1]
                return u[0]
            def integral(lo, hi):
                if hi <= lo:
                    return 0.
                v = [temperature(lo+(hi-lo)*(t+1)/2) for t in nodes]
                return (hi-lo)*(w @ v)/2
            expected = []
            for n in range(7, 0, -1):
                lo, hi = h*(n-1)/7, h*n/7
                expected.append((integral(lo, min(hi, jump))+integral(max(lo, jump), hi))*7/h)
            x = cap_response(support_argument=L*np.sqrt(lateral+1j*omega*CV/K),
                             support_resistance=L/K, lateral_per_m2=lateral, omega=omega,
                             source_depth_m=.37*h, slices=7, **CAP)
            np.testing.assert_allclose([x["flux_ratio"], x["top_m2K_W"], *x["slices_m2K_W"]],
                                       [state[1], temperature(h), *expected], rtol=1e-9, atol=1e-16)
            assert abs(1-x["flux_ratio"]-h*(1.5*lateral+1j*omega*1.7e6)*x["mean_m2K_W"]) < 1e-12


@lru_cache(None)
def sample(hz, fraction, fine):
    n, size, count = (384, 24, 32) if fine else (256, 16, 16)
    u, w = np.polynomial.legendre.leggauss(size)
    xy = np.stack(np.meshgrid(*[L*(a+(b-a)*(u+1)/2) for a, b in A]), axis=-1).reshape(-1, 2)
    cap = dict(CAP, source_depth_m=fraction*CAP["thickness_m"], slices=count)
    data = problem(hz, n, None, sample_xy_m=xy.tolist(), thermal_cap=cap)
    for key in ("heat_W", "force_N"):
        data[key] *= .048 if hz else .06
    r = guided_patch(**data)
    return np.array(r["coating_slices_K"]), np.array(r["joint"]), np.outer(w, w).ravel()/4


def result(hz, fraction, fine=False):
    dc, path, weights = sample(0., fraction, fine)
    ac, motion, _ = sample(hz, fraction, fine)
    n = len(dc)
    r = guided_coating(wavelength_nm=633., substrate_n=1.52,
                       layers=[dict(LAYER, thickness_nm=101./n)]*n, reference_K=300.,
                       valid_K=[290., 310.], weights=weights, temperature_K=300+dc.real,
                       temperature_peak_K=ac, opd_m=path.real, opd_peak_m=motion)
    return np.array([r[s]["total"] for s in ("positive", "negative")])


def study():
    for ratio in RATIOS:
        hz = F0*ratio
        ref = result(hz, .37)
        changes = result(hz, .37, True)-ref
        errors = result(hz, 0.)-ref
        print(ratio, "buried", ref, "changes", changes, "outer minus buried", errors, flush=True)
        budget = .01*abs(ref)+1e-9
        ok = abs(changes) <= budget
        yield [ok, ok & (abs(errors) <= budget)]


if __name__ == "__main__":
    control()
    print("counts", np.array(list(study())).sum(axis=0))
