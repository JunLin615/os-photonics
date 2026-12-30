"""Independent through-thickness checks and a temperature-loaded coating."""
import numpy as np
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_cap import cap_response
from os_photonics.guided_coating import guided_coating
from guided_patch import L, K, CV, HEAT, F0, A, PUMP, problem
from guided_coating import LAYER, RATIOS


CAP = dict(thickness_m=101e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)


def control():
    def transfer(h, k, c):
        v = np.sqrt(lateral+1j*omega*c/k)
        if v == 0:
            return np.array([[1, h/k], [0, 1]])
        ch, sh = np.cosh(v*h), np.sinh(v*h)
        return np.array([[ch, sh/(k*v)], [k*v*sh, ch]])
    u, w = np.polynomial.legendre.leggauss(16)
    for ratio in (0., *RATIOS):
        omega = 2*np.pi*ratio*F0
        for i, j in ((0, 0), (1, 1), (3, 2)):
            lateral = (np.pi/L)**2*(i*i+j*j)
            base = np.array([[1, 1e-7], [0, 1]]) @ transfer(L, K, CV)[:, 1]
            surface = transfer(101e-9, 1.5, 1.7e6) @ base
            level = [transfer(101e-9*(1+t)/2, 1.5, 1.7e6)[0] @ base for t in u]
            targets = np.array([base[1], w @ level/2, surface[0]])/surface[1]
            a = L*np.sqrt(lateral+1j*omega*CV/K)
            r = cap_response(support_argument=a, support_resistance=L/K,
                             lateral_per_m2=lateral, omega=omega, **CAP)
            np.testing.assert_allclose([r["flux_ratio"], r["mean_m2K_W"], r["top_m2K_W"]],
                                       targets, rtol=1e-9, atol=1e-16)
            loss = 101e-9*(1.5*lateral+1j*omega*1.7e6)*r["mean_m2K_W"]
            assert abs(r["flux_ratio"]+loss-1) < 1e-12


def study(hz, order, size, cap):
    u, w = np.polynomial.legendre.leggauss(size)
    xy = np.stack(np.meshgrid(*[L*(lo+(hi-lo)*(u+1)/2) for lo, hi in A]), axis=-1).reshape(-1, 2)
    def values(f, scale):
        data = problem(f, order, None, sample_xy_m=xy.tolist(), thermal_cap=cap)
        data["force_N"] *= scale
        data["heat_W"] *= scale
        result = guided_patch(**data)
        return np.array(result["coating_mean_K"]), np.array(result["joint"])
    dc, path = values(0., .06)
    ac, motion = values(hz, .048)
    result = guided_coating(wavelength_nm=633., substrate_n=1.52, layers=[LAYER], reference_K=300.,
                            valid_K=[290., 310.], weights=np.outer(w, w).ravel()/4,
                            temperature_K=300+dc.real, temperature_peak_K=ac,
                            opd_m=path.real, opd_peak_m=motion)
    return np.array([result[sign]["total"] for sign in ("positive", "negative")])


def check():
    area = L**2*np.prod([b-a for a, b in PUMP])
    upper = .108*HEAT/area*(L/K+1e-7+101e-9/1.5)
    print("uniform flux upper K", upper)
    assert upper < 10
    counts = []
    for ratio in RATIOS:
        hz = ratio*F0
        ref = study(hz, 256, 16, CAP)
        control = study(hz, 384, 24, CAP)
        ideal = study(hz, 256, 16, dict(CAP, thickness_m=1e-20, contact_m2K_W=0.))
        budget = .01*abs(ref)+1e-9
        print(ratio, "cap", ref, "control change", control-ref, "ideal change", ideal-ref)
        counts.append([abs(control-ref) <= budget, abs(ideal-ref) <= budget])
    resolved, passed = np.asarray(counts).transpose(1, 0, 2)
    print("resolved", resolved.sum(axis=0), "ideal passes", (resolved & passed).sum(axis=0))


if __name__ == "__main__":
    control()
    check()
