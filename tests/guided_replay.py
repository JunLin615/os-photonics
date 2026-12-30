"""Independent optical field with two unequal heat densities."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_replay import replay, motion_bands


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=2)
    probe = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=633.,
                 layers=[dict(n=1.8, thickness_nm=120., expansion_per_K=0., dn_dK=.0001)])
    spec = dict(thermal=thermal, coating=probe, frequency_Hz=5e4, bath_K=300., subdivisions=2, phases=16,
                E_Pa=1e6, nu=0., density_kg_m3=1000., mass_per_s=2e4, alpha_per_K=1e-8)
    result = replay(**spec, power_W=[[.01, .02], [.003j, .007]])
    assert result["status"] == "computed"
    heat = result["support_W"]
    np.testing.assert_allclose(heat[0], .03, atol=1e-15, rtol=0.)
    ac = np.fft.rfft(result["temperature_K"], axis=0, norm="forward")[1].mean()
    storage = 2j*np.pi*5e4*120e-9*1e-8*1.7e6*ac
    np.testing.assert_allclose(heat[1]+storage, .003j+.007, atol=1e-14, rtol=0.)
    orders = [0, 1, -1, 2, -2]
    bands = motion_bands(reflection=result["reflection"], opd_m=result["opd_m"],
                         wavelength_nm=633., orders=orders)
    ref = np.fft.fft(result["field"], norm="forward")[orders]
    np.testing.assert_allclose(bands["total"], ref, atol=1e-15, rtol=0.)
    with np.testing.assert_raises(ValueError):
        motion_bands(reflection=[1.]*8, opd_m=[1j], wavelength_nm=633., orders=[1])
    requests = [dict(task="filmports", polarization="s", angle_deg=0., incident_n=1., substrate_n=1.52,
                     wavelength_nm=633., incident=[[1, 0], [0, 0]],
                     layers=[dict(n=[1.8+.0001*(t-300.), 0.], thickness_nm=60.) for t in row])
                for row in result["temperature_K"]]
    for i, item in enumerate(solve(requests)):
        ref = complex(*item["result"]["outgoing"][0])
        angle = 2*np.pi*i/16
        dc, ac = result["opd_m"]
        field = ref*np.exp(2j*np.pi*(dc+2*(ac*np.exp(1j*angle)).real)/633e-9)
        np.testing.assert_allclose(result["field"][i], field, atol=1e-14, rtol=0.)
    assert replay(**spec, power_W=[[.01, .01], [.006, .001]])["status"] == "negative_power"
    assert replay(**spec, power_W=[[.01, .01], [.00499, .001]])["status"] == "unresolved_power"
    assert replay(**spec, power_W=[[.1, .1]])["status"] == "outside_range"


if __name__ == "__main__":
    check()
