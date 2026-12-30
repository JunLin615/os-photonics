"""Uniform slab decay comparison and synthetic drive confinement."""
import numpy as np
from os_photonics.guided_confinement import confinement, _delay
from os_photonics.guided_thermal_report import example


def check():
    # Unit diffusivity on [0,1], insulated front, fixed rear. For
    # initial unit temperature the integrated front excess is 1/2.
    n = np.arange(100)
    w = (n+.5)*np.pi
    for tail in (.25, .01, 1e-5, 1e-9):
        delay = _delay(.5, 1., tail)
        front = np.sum(2*(-1.)**n*np.exp(-w*w*delay)/w)
        assert 0 < front < tail
    data = dict(example("weighted"), tail_K=1e-5, peak_W=.27, incident_W=.605,
                rates_per_s=[1000., 5000., 10000., 1e6])
    del data["source"], data["method"]
    result = confinement(**data)
    assert result["status"] == "exit"
    assert result["checks"][-1]["status"] == "unresolved_memory"
    for row in result["checks"]:
        if row["status"] != "exit":
            continue
        delta = row["limit_s"]-result["entry_s"]-1/data["frequency_Hz"]
        left = row["envelope_K"]*np.exp(-delta*row["rate_per_s"])
        assert left < result["excess_K"]+data["guard_K"]
        assert row["limit_s"] >= result["limit_s"]
    nominal = confinement(**dict(data, incident_W=.6))
    assert nominal["status"] == "unresolved" and nominal["limit_s"] is None
    for bad in (dict(tail_K=-1.), dict(rates_per_s=[]), dict(iterations=-1)):
        with np.testing.assert_raises(ValueError):
            confinement(**dict(data, **bad))


if __name__ == "__main__":
    check()
