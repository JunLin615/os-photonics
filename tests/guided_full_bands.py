"""Uniform illumination and moving-support controls on two readout grids."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_full_bands import full_bands
from os_photonics.guided_moment_bands import feedback_bands, _alias_factor, _weights


def check():
    for n in (8, 64):
        m = np.arange(n, 12*n)
        angle = np.pi*(np.arange(n)+.5)/n
        sampled = _weights(n) @ np.cos(np.outer(angle, m))
        exact = np.array([np.zeros(len(m)), 2*np.sin(m*np.pi/2)/(m*np.pi)])
        width = 2/n
        envelope = abs(sampled-exact) @ (2*np.exp(-width*m))
        assert max(envelope) <= 4*_alias_factor(n, width)*np.exp(-n*width)/(1-np.exp(-width))
    data = example()
    spec = dict(thermal=dict(data["thermal"], count=2), length_m=1e-4, modes=32, frequency_Hz=1e4,
                edges=[0., 1.], pump=dict(data["pump"], dn_dK=0., dk_dK=0.),
                incident_W=[.03], peak_W=[.01], radius_K=.01, bath_K=300.,
                steps=100, tolerance_K=1e-10, phases=32, order=6, degree=6,
                coating=data["coating"], mechanics=data["mechanics"], samples=64, orders=[1, -1, 2, -2])
    probes = [dict(modes=m, midpoints=512, strips=(.5, .1)) for m in (32, 64)]
    v = full_bands(**spec, probes=probes, expansion=128, strip=2.)
    finite = feedback_bands(**spec, midpoints=512)
    for r in v["probes"]:
        assert r["status"] == "bounded"
        assert r["spatial_rms_K"] == r["spatial_motion"] == 0.
        np.testing.assert_allclose(finite["local"]["field"], r["local"]["field"], atol=1e-14, rtol=0.)
        np.testing.assert_allclose(r["common"]["field"], r["local"]["field"], atol=1e-14, rtol=0.)
    tilted = dict(spec, edges=[0., .25, 1.], incident_W=[.015, .025], peak_W=[.002, -.003])
    unresolved = full_bands(**tilted, probes=probes, expansion=256, strip=2.)["probes"][0]
    assert unresolved["status"] == "unresolved_probe_range", unresolved
    probes = [dict(modes=m, midpoints=2048, strips=(.5, .01)) for m in (256, 512)]
    a, b = full_bands(**tilted, probes=probes, expansion=256, strip=2.)["probes"]
    assert 0 < b["spatial_rms_K"] < a["spatial_rms_K"]
    delta = abs(a["local"]["field"]-b["local"]["field"])
    assert np.all(delta <= (a["local"]["error"]+b["local"]["error"])[:, None, None])
    joint = a["local_alternatives"]["joint"]+b["local_alternatives"]["joint"]
    assert np.all(delta <= joint[:, None, None])
    assert np.all(a["local_alternatives"]["joint"] < a["local"]["error"])


if __name__ == "__main__":
    check()
