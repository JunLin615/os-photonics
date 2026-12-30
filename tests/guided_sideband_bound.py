"""Thermal transfer tail samples and direct fine-phase alias comparison."""
import numpy as np
from os_photonics.guided_feedback import thermal_matrix, _support_factor, pump_jacobian
from os_photonics.guided_replay import replay
from os_photonics.guided_sideband_bound import sideband_bound, _tail


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=3)
    pump = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=532.,
                thickness_nm=120., n=[2.1, .08], dn_dK=0., dk_dK=0.)
    coating = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=633.,
                   layers=[dict(n=1.8, thickness_nm=120., expansion_per_K=0., dn_dK=.0001)])
    mech = dict(E_Pa=1e6, nu=0., density_kg_m3=1000., mass_per_s=2e4, alpha_per_K=1e-8)
    loss, _ = pump_jacobian(**pump, temperature_K=np.full(3, 300.))
    shared = dict(thermal=thermal, power_W=[.1*loss, .015*loss], frequency_Hz=5e4, bath_K=300.,
                  subdivisions=2, coating=coating)
    spec = dict(**shared, pump=pump, incident_W=.1, peak_W=.03, phases=1024, radius_K=.01,
                samples=256, mechanics=mech, strip=.1, orders=[1, -1, 2, -2])
    r = sideband_bound(**spec)
    assert r["status"] == "bounded"
    ref = replay(**shared, **mech, phases=4096)
    field = np.fft.fft(ref["field"], norm="forward")[spec["orders"]]
    assert np.all(abs(field-r["field"]) <= r["alias_error"])
    for start in (1e3, 1e5, 1e7):
        bound = _tail(thermal, start, **mech)
        for hz in np.geomspace(start, start*1000, 32):
            ratio = thermal_matrix(**thermal, frequency_Hz=float(hz))[2]
            assert max(abs(ratio)) <= 1.
            assert max(abs(_support_factor(thermal, hz, **mech)*ratio)) <= bound
    with np.testing.assert_raises(ValueError):
        sideband_bound(**dict(spec, mechanics=dict(mech, mass_per_s=0.)))


if __name__ == "__main__":
    check()
