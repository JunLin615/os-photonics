"""Analytic uniform-slab heat response and transient power-error decisions."""
import numpy as np
from os_photonics.guided_disturbance import _forcing, _rolling
from os_photonics.guided_thermal_report import assess, example


def check():
    material = dict(capacity_J_m3K=1., conductivity_W_mK=1.)
    board = dict(material, area_m2=1., height_m=.6,
                 cap=dict(material, thickness_m=.4, contact_m2K_W=0.))
    dc, speed = _forcing(board, np.full(8, .4/8))
    np.testing.assert_allclose([dc, speed], [.32, 1.], rtol=1e-14)
    # Uniform unit heating per length only in the front 40%. Expand
    # in cos(k x), insulated at x=0, fixed bath at x=1.
    k = np.pi*(.5+np.arange(4096))
    for t in (.001, .01, .05, .1, 1., 10.):
        temp = np.sum(2*np.sin(.4*k)/k**3*(-np.expm1(-k*k*t)))
        assert 0 < temp <= min(dc, t*speed)+1e-10
    np.testing.assert_allclose(temp, dc, rtol=1e-9)

    # Repeated pulses at the duty limit, including the entire remote past.
    single = np.sum(-2*np.sin(.4*k)/k**3*np.expm1(-k*k*.01))
    exceeds_adiabatic_pulse = []
    for window in (.2, 1., 10.):
        response = np.sum(2*np.sin(.4*k)/k**3*np.expm1(-k*k*.01)/np.expm1(-k*k*window))
        allowance = _rolling(dc, speed, .5, .01, window)
        assert single <= response <= allowance+1e-10
        exceeds_adiabatic_pulse.append(.01 < response)
    # At the longest period heat leakage outweighs accumulation. Preserve
    # the failed hypothesis that every peak exceeds the adiabatic pulse.
    assert exceeds_adiabatic_pulse == [True, True, False]
    assert _rolling(dc, speed, .5, 0., .01) == 0.

    case = example("disturbance")
    case.update(pump=dict(case["pump"], thickness_nm=4e8, wavelength_nm=532*4e8/101,
                          dn_dK=0., dk_dK=0.), thermal=board, frequency_Hz=.1,
                incident_W=.1, peak_W=.02, bath_K=305., initial_K=.0001, rates_per_s=[1., 3.],
                segments=16, cells=64, phases=32, samples=16, order=4, iterations=6,
                errors=[[.001, .01], [.001, .1], [.001, None]])
    result = assess(**case)["disturbance"]
    assert result["ratio"] == 0. and result["status"] == "computed"
    bounds = [c["conditional_bound_K"] for c in result["checks"]]
    assert .0001 < bounds[0] < bounds[1] <= bounds[2]
    for c in result["checks"]:
        assert [r["status"] for r in c["after_stop"]] == ["decay_after_stop", "unresolved_memory"]
    repeated = assess(**dict(case, paired=True, errors=[[.001, .01, .2]]))["disturbance"]["checks"][0]
    assert repeated["window_s"] == .2 and repeated["on_s"] == .01
    assert bounds[0] < repeated["conditional_bound_K"] <= bounds[-1]
    for pair in ([.1, .1], [.001, -1.], [True, None], [.001, None, .1], [.001, .2, .1]):
        with np.testing.assert_raises(ValueError):
            assess(**dict(case, errors=[pair]))


if __name__ == "__main__":
    check()
