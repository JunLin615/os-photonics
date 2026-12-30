"""Resistance integral, contact jump and nominal projected temperature checks."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_invariance import invariant
from os_photonics.guided_temperature_range import screened_cycle
from os_photonics.guided_shoot import shoot


def check():
    data = example()
    thermal = data["thermal"]
    cap = thermal["cap"]
    spec = dict(pump=data["pump"], thermal=thermal, bath_K=300.)
    row = invariant(**spec, power_limit_W=.32, ceiling_K=310., segments=64, guard_K=1e-6)
    assert row["status"] == "invariant"
    area = thermal["area_m2"]
    depth = (np.arange(64)+.5)/64
    r = (thermal["height_m"]/thermal["conductivity_W_mK"]+cap["contact_m2K_W"]
         +(1-depth)*cap["thickness_m"]/cap["conductivity_W_mK"])/area
    np.testing.assert_allclose(row["film_K"][0], 300.+r @ row["heat_W"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(row["film_K"][-1]-row["support_front_K"],
                               row["flux_W"][-1]*cap["contact_m2K_W"]/area)
    dc = shoot(**spec, incident_W=.2, steps=128, residual_limit=1e-11)
    assert dc["status"] == "computed" and 300. < dc["top_K"] < row["film_K"][0]
    orbit = screened_cycle(**spec, incident_W=.2, peak_W=.12, frequency_Hz=data["frequency_Hz"],
                           degree=20, order=16, phases=64, steps=200, tolerance_K=1e-10,
                           segments=256, guard_K=1e-7)
    assert orbit["extrema"]["maximum_K"][1] < row["film_K"][0]
    assert invariant(**spec, power_limit_W=.6, ceiling_K=320., segments=64,
                     guard_K=1e-6)["status"] == "unresolved_ceiling"


if __name__ == "__main__":
    check()
