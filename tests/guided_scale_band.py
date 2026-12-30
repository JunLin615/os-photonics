"""Test thermal rescaling against contact finite volumes and the zero-radius limit."""
from flint import ctx
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_thermal_report import example
from os_photonics.guided_ramp_arb import slow_band
from os_photonics.guided_scale_band import scaled_band


def response(chi, eta, t):
    data = example("weighted")["thermal"]
    cap = data["cap"]
    area = data["area_m2"]
    n = 8
    x = np.r_[np.full(n, cap["thickness_m"]/n), np.full(n, data["height_m"]/n)]
    k = np.repeat([cap["conductivity_W_mK"], data["conductivity_W_mK"]], n)*chi
    c = np.repeat([cap["capacity_J_m3K"], data["capacity_J_m3K"]], n)*eta
    resistance = x/(k*area)
    links = .5*(resistance[1:]+resistance[:-1])
    links[n-1] += cap["contact_m2K_W"]/(area*chi)
    diff = np.diff(np.eye(2*n), axis=0)
    loss = diff.T@np.diag(1/links)@diff
    loss[-1, -1] += 2/resistance[-1]
    source = np.r_[np.linspace(.001, .02, n), np.zeros(n)]
    steady = np.linalg.solve(loss, source)
    return steady-expm(-t*loss/(x*c*area)[:, None])@steady


def run():
    for t in (1e-8, 2e-6, 1e-4):
        bound = response(1., 1., t*.99/1.01)/1.01
        for chi, eta in ((.99, .99), (.99, 1.01), (1.01, .99), (1.01, 1.01), (.997, 1.003)):
            actual = response(chi, eta, t)
            equivalent = response(1., 1., t*chi/eta)/chi
            np.testing.assert_allclose(actual, equivalent, rtol=1e-8, atol=1e-8)
            assert min(actual-bound) > -1e-8
    ref = slow_band(".08", 5, segments=64, steps=24, drift_shape="box", local=True)
    for tied in (False, True):
        row = scaled_band(".08", radius_ppm=0, tied=tied, segments=64, steps=24)
        assert row["limit_cycles"] == ref["limit_cycles"] and row["status"] == ref["status"]
    with np.testing.assert_raises(ValueError):
        scaled_band(".08", radius_ppm=1000000, tied=False)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
