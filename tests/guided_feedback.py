"""Independent optical perturbations and zero-frequency thermal slope."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_feedback import harmonic, operating_point, pump_jacobian


def check():
    pump = dict(wavelength_nm=532., thickness_nm=101., substrate_n=1.52, reference_K=300.,
                valid_K=[300., 320.], n=[2.1, .08], dn_dK=-.003, dk_dK=.004)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, count=8,
                   cap=dict(thickness_m=101e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7))
    def optical(t):
        layers = [dict(n=[2.1-.003*d, .08+.004*d], thickness_nm=101./8) for d in t-300]
        return dict(task="filmports", incident_n=1, substrate_n=1.52, polarization="s",
                    incident=[[1, 0], [0, 0]], angle_deg=0., wavelength_nm=532., layers=layers)
    t = np.linspace(304., 309., 8)
    a, j = pump_jacobian(**pump, temperature_K=t)
    step = .001
    run = solve([optical(t)]+[optical(t+s*d*step) for d in np.eye(8) for s in (1., -1.)])
    values = np.array([x["result"]["layer_W_m"] for x in run])
    np.testing.assert_allclose(a, values[0], atol=1e-13, rtol=0.)
    np.testing.assert_allclose(j, ((values[1::2]-values[2::2])/(2*step)).T, atol=1e-12, rtol=1e-8)

    def dc(p):
        return operating_point(thermal=thermal, pump=pump, incident_W=p, bath_K=300.,
                               tolerance_K=1e-12, steps=200)
    assert dc(5.)["status"] == "unresolved_range"
    for p in (.04, .2, .6):
        r = dc(p)
        assert r["status"] == "local"
        h = harmonic(thermal=thermal, frequency_Hz=0., incident_W=p, peak_W=p,
                     fractions=r["fractions"], jacobian_K_inv=r["jacobian_K_inv"],
                     E_Pa=1e6, nu=0., alpha_per_K=1.5e-8, density_kg_m3=1000., mass_per_s=2e4)
        delta = 1e-5
        slope = (dc(p+delta)["temperature_K"]-dc(p-delta)["temperature_K"])/(2*delta)
        np.testing.assert_allclose(h["temperature_K"], slope*p, rtol=1e-8)


if __name__ == "__main__":
    check()
