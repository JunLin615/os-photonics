"""Continuous moments with a saturated density cap and an exact DC kernel."""
import numpy as np
from os_photonics.guided_continuous import continuous_depth, sheet_grid


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=1)
    coarse = sheet_grid(thermal=thermal, peak_W=.004, frequency_Hz=0., segments=10)
    # DC mean due to a sheet at normalized depth x.
    def exact(x):
        return .004/1e-8*(1.1e-6+120e-9/1.5*(1-x*x)/2)
    x = np.linspace(0., 1., 11)
    np.testing.assert_allclose(coarse["heat_K"][0], exact(x), rtol=1e-13)
    midpoint = (exact(x[1:])+exact(x[:-1]))/2
    np.testing.assert_allclose(exact(x[:-1]+.05)-midpoint, coarse["error_K"], rtol=1e-10)
    args = dict(source="DC", thermal=thermal, peak_W=.004, frequencies_Hz=[0.],
                observed_K=[[.45]], error_K=[[1.]], density_cap=1.25, segments=10, tangents=8)
    result = continuous_depth(**args)
    assert result["status"] == "outer" and "witnesses" not in result["depth"]
    np.testing.assert_allclose(result["depth"]["interval"], [.4, .6])
    np.testing.assert_allclose(result["outer_half"]["interval"], [.375, .625])
    uniform = continuous_depth(**dict(args, density_cap=1.))
    np.testing.assert_allclose(uniform["depth"]["interval"], [.5, .5])
    assert continuous_depth(**dict(args, observed_K=[[10.]]))["status"] == "incompatible"
    for bad in (dict(density_cap=.9), dict(tangents=0), dict(segments=3)):
        with np.testing.assert_raises(ValueError):
            continuous_depth(**dict(args, **bad))


if __name__ == "__main__":
    check()
