"""Independent replacement of substrate conductivity and heat capacity."""
import numpy as np
from os_photonics.guided_feedback import port_matrix, thermal_matrix, _support_factor
from os_photonics.guided_periodic import periodic
from os_photonics.guided_cycle import example


def check():
    data = example()
    settings = dict(data["solve"], order=4, phases=24)
    thermal = data["thermal"]
    mechanics = data["mechanics"]
    shared = {key: data[key] for key in ("pump", "coating", "bath_K", "incident_W", "peak_W", "frequency_Hz")}
    spec = dict(**settings, **shared, **mechanics, thermal=thermal)
    def impedance(hz, k, c):
        x = 1e-4*np.sqrt(2j*np.pi*hz*c/k)
        return 1e4/k*(np.tanh(x)/x if hz else 1.)
    for hz in (0., 1e3, 1e5, 1e7):
        expected = thermal_matrix(**dict(thermal, conductivity_W_mK=57., capacity_J_m3K=2e6), frequency_Hz=hz)
        updated = port_matrix(**thermal, frequency_Hz=hz, support_K_W=impedance(hz, 57., 2e6))
        for a, b in zip(expected, updated):
            np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-14)
    hz = [m*data["frequency_Hz"] for m in range(5)]
    port = dict(frequency_Hz=hz, opd_m_W=[_support_factor(thermal, f, **mechanics) for f in hz],
                impedance_K_W=[impedance(f, 100., 1e6) for f in hz])
    a = periodic(**spec)
    b = periodic(**spec, support_port=port)
    for key in ("positive", "negative", "power_W", "temperature_rise_K", "opd_m"):
        np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=1e-14)
    for bad in (dict(frequency_Hz=hz[::-1]), dict(impedance_K_W=[101.]*5),
                dict(impedance_K_W=[100., 1j, 1j, 1j, 1j])):
        with np.testing.assert_raises(ValueError):
            periodic(**spec, support_port=dict(port, **bad))


if __name__ == "__main__":
    check()
