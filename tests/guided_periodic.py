"""Optical transfer control and a decoupled pump with exact first thermal harmonic."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_periodic import periodic, _stack
from os_photonics.guided_feedback import thermal_matrix


def check():
    index = np.array([[2+.1j, 1.8+.07j], [1.3+.03j, 1.6+.06j]])
    requests = [dict(task="filmports", polarization="s", angle_deg=0., incident_n=1., substrate_n=1.52,
                     wavelength_nm=532., incident=[[1, 0], [0, 0]],
                     layers=[dict(n=[x.real, x.imag], thickness_nm=60.) for x in row]) for row in index]
    r, a = _stack(index, 1.52, 2*np.pi*60/532)
    for i, item in enumerate(solve(requests)):
        ref = item["result"]
        np.testing.assert_allclose(r[i], complex(*ref["outgoing"][0]), atol=1e-14, rtol=0.)
        np.testing.assert_allclose(a[i], ref["layer_W_m"], atol=1e-14, rtol=0.)

    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=2)
    optical = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52)
    pump = dict(optical, n=[2., .1], dn_dK=0., dk_dK=0., wavelength_nm=532., thickness_nm=120.)
    probe = dict(optical, layers=[dict(n=1.8, thickness_nm=120., expansion_per_K=0., dn_dK=.0001)],
                 wavelength_nm=633.)
    case = dict(thermal=thermal, pump=pump, coating=probe, incident_W=.05, frequency_Hz=5e4,
                bath_K=300., tolerance_K=1e-11, steps=20, order=5, phases=24,
                E_Pa=1e6, nu=0., density_kg_m3=1000., mass_per_s=2e4, alpha_per_K=1e-8)
    result = periodic(**case, peak_W=.03)
    assert result["status"] == "computed"
    g, _, _ = thermal_matrix(**thermal, frequency_Hz=5e4)
    np.testing.assert_allclose(result["power_W"][1], .3*result["power_W"][0], atol=1e-14)
    np.testing.assert_allclose(result["temperature_rise_K"][1], g @ result["power_W"][1], atol=1e-14)
    np.testing.assert_allclose(result["temperature_rise_K"][2:], 0., atol=1e-14)
    steady = periodic(**case, peak_W=0.)
    np.testing.assert_allclose(steady["positive"], 0., atol=1e-14)
    np.testing.assert_allclose(steady["negative"], 0., atol=1e-14)


if __name__ == "__main__":
    check()
