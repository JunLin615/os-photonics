"""Compare both field sidebands with a sampled Airy reflection."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from os_photonics import solve
from os_photonics.guided_temperature import guided_temperature
from os_photonics.guided_coating import guided_coating
from guided_counts import RATIOS
from guided_patch import response, L, K, F0, CV, HEAT, A, PUMP

LAYER = dict(n=1.9, thickness_nm=101., dn_dK=1.5e-4, expansion_per_K=2e-5)
WAVE = 633
BETA = 2*np.pi*1e9/WAVE


def field(t):
    n = 1.9+1.5e-4*t
    d = 101e-9*(1+2e-5*t)
    a = (1-n)/(1+n)
    b = (n-1.52)/(n+1.52)*np.exp(2j*BETA*n*d)
    return (a+b)/(1+a*b)


def build(ratio, size, terms, order, divisions):
    hz = ratio*F0
    thermal = guided_temperature(size_m=[L]*3, pump_m=[[x*L for x in r] for r in PUMP],
                                 dc_W=.06*HEAT, peak_W=.048*HEAT, frequency_Hz=hz,
                                 conductivity_W_mK=K, capacity_J_m3K=CV, order=order,
                                 divisions=divisions)
    assert thermal["peak_rise_K"][1] <= 10
    u, w = np.polynomial.legendre.leggauss(size)
    xy = np.stack(np.meshgrid(*[L*(lo+(hi-lo)*(u+1)/2) for lo, hi in A]), axis=-1).reshape(-1, 2)
    grid = np.linspace(0, L, divisions+1)
    def sample(key):
        return RegularGridInterpolator((grid, grid), thermal[key])(xy)
    static = response(0., terms, None, sample_xy_m=xy.tolist())[2]
    peak = response(hz, terms, None, sample_xy_m=xy.tolist())[2]
    return dict(wavelength_nm=WAVE, substrate_n=1.52, layers=[LAYER], reference_K=300.,
                valid_K=[290., 310.], weights=np.outer(w, w).ravel()/4,
                temperature_K=300+sample("front_dc_K"), temperature_peak_K=sample("front_peak_K"),
                opd_m=.06*static.real, opd_peak_m=.048*peak)


def exact(data, count):
    phase = np.exp(2j*np.pi*np.arange(count)/count)
    t = data["temperature_K"][:, None]-300+np.outer(data["temperature_peak_K"], phase).real
    path = data["opd_m"][:, None]+np.outer(data["opd_peak_m"], phase).real-2*101e-9*2e-5*t
    reflected = data["weights"] @ (field(t)*np.exp(1j*BETA*path))
    return np.fft.fft(reflected)[[1, -1]]/count


def study():
    for ratio in RATIOS:
        base = build(ratio, 16, 256, 128, 256)
        refined = build(ratio, 24, 384, 256, 512)
        r = guided_coating(**base)
        d = base["temperature_K"]-300
        if ratio == RATIOS[0]:
            queries = [dict(task="film", wavelength_nm=WAVE, substrate_n=1.52, angle_deg=0,
                            polarization="s", layers=[dict(n=1.9+1.5e-4*t, thickness_nm=101*(1+2e-5*t))])
                       for t in d]
            actual = [complex(*row["result"]["r"]) for row in solve(queries)]
            np.testing.assert_allclose(actual, field(d), atol=1e-11, rtol=0.)
        ref = exact(base, 128)
        assert max(abs(ref-exact(base, 256))) <= 1e-12
        changes = abs(ref-exact(refined, 128))
        budget = .01*abs(ref)+1e-9
        errors = np.array([[r[s][k] for s in ("positive", "negative")]
                           for k in ("support", "total")])-ref
        print(ratio, "reference", ref, "changes", changes, "errors", errors, "budget", budget)
        yield [changes <= budget, *(abs(errors) <= budget)]


if __name__ == "__main__":
    passes = np.array(list(study()))
    print("resolved", passes[:, 0].sum(axis=0), "counts", (passes[:, :1] & passes[:, 1:]).sum(axis=0))
