"""Two pump materials with finite thermal boundary resistances."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_pump import example
from os_photonics.guided_projection import projected_return


def calculate(n, *, contact=True, uniform=False):
    data = example()
    thermal, pump, probe = [], [], []
    for d, k, c, r, index, optics, dn, alpha in (
            (67., .65, 1.3e6, 8e-8 if contact else 0., [1.52, .04], 1.48, -6e-5, 1e-5),
            (109., 3.2, 2.1e6, 1e-7, [2.15, .07], 2.01, 1.6e-4, 1.8e-5)):
        for i in range(n):
            thermal.append(dict(thickness_m=d*1e-9/n, conductivity_W_mK=k, capacity_J_m3K=c,
                                contact_m2K_W=r if i == n-1 else 0.))
            probe.append(dict(n=optics, thickness_nm=d/n, dn_dK=dn, expansion_per_K=alpha))
            pump.append(dict(n=index, thickness_nm=d/n))
    def absorption(layers):
        r = solve(dict(task="filmports", incident_n=1., polarization="s", wavelength_nm=532.,
                       substrate_n=1.52, layers=layers, incident=[[1, 0], [0, 0]]))["result"]
        assert r["passive"] and abs(r["balance_error_W_m"]) <= 1e-10
        return np.array(r["layer_W_m"])
    bins = absorption(pump)
    unsplit = absorption([dict(m, thickness_nm=m["thickness_nm"]*n) for m in pump[::n]])
    np.testing.assert_allclose(bins.reshape(2, n).sum(axis=1), unsplit, atol=1e-10, rtol=0.)
    if uniform:
        bins = np.array([m["thickness_m"] for m in thermal])
    cap = dict(layers=thermal, source_fractions=(bins/bins.sum()).tolist())
    resistance = 1e-6+sum(m["thickness_m"]/m["conductivity_W_mK"]+m["contact_m2K_W"] for m in thermal)
    assert .0072*resistance/(35e-6*46e-6) < 10
    out = []
    for ratio in (.95, 1.75, 3.03):
        patch = dict(data["material"], size_m=data["size_m"], pump_m=data["pump_m"], orders=[96]*2,
                     thermal_cap=cap, frequency_Hz=ratio*np.sqrt(1e3).item()/4e-4)
        r = projected_return(patch=patch, probe_m=data["probe_m"], bath_K=300., quadrature=12,
                             heat_W=[.004, .0032], force_N=data["force_N"],
                             coating=dict(data["coating"], layers=probe))["corrected"]
        out.extend([[r[s][k] for k in ("total", "support", "coating")] for s in ("positive", "negative")])
    return np.array(out)


if __name__ == "__main__":
    ref = calculate(32)
    last = calculate(16)
    ok = abs(last-ref) <= .005*abs(ref)+1e-9
    print("reference", ref, "resolved", ok.sum(axis=0))
    for n, v in [(2, calculate(2)), (4, calculate(4)), (8, calculate(8)), (16, last),
                 ("perfect", calculate(32, contact=False)), ("uniform", calculate(32, uniform=True))]:
        print(n, v-ref, (ok & (abs(v-ref) <= .01*abs(ref)+1e-9)).sum(axis=0))
