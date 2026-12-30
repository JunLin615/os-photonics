"""Compare static deposition with the DC channel of periodic diffusion."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_index import layer_index, depth_index
from os_photonics.guided_feedback import operating_point
from os_photonics.guided_moment_cycle import moment_cycle


def check():
    data = example()
    for n in (8, 16):
        common = dict(thermal=dict(data["thermal"], count=n), bath_K=data["bath_K"], pump=data["pump"])
        settings = dict(common, steps=200, tolerance_K=1e-10)
        for power in (.04, .2):
            row = layer_index(**settings, incident_W=power)
            periodic = moment_cycle(**settings, incident_W=[power], peak_W=[0.], length_m=1e-4,
                                    frequency_Hz=1e4, degree=2, edges=[0., 1.], modes=0,
                                    phases=8, order=1)
            assert row["status"] == periodic["status"] == "computed"
            np.testing.assert_allclose(row["temperature_K"], 300+periodic["temperature_rise_K"][0, 0],
                                       rtol=0., atol=1e-8)
            if n == 8 and power == .2:
                uniform = operating_point(**settings, incident_W=power)
                fine = depth_index(**common, incident_W=power, nodes=33, tolerance=1e-9, max_nodes=2049)
                assert uniform["status"] == "local" and fine["status"] == "computed"
                assert 0 < uniform["top_K"]-fine["top_K"] < 1e-5 < row["top_K"]-fine["top_K"]
                assert 1e-7 < row["absorbed_W"]-fine["absorbed_W"] < 1.5e-7
    assert layer_index(**settings, incident_W=2.)["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
