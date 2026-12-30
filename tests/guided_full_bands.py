"""Uniform illumination and moving-support controls on two readout grids."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_full_bands import full_bands, _project_motion, _project_temperature
from os_photonics.guided_moment_bands import feedback_bands, _alias_factor, _weights


def check_projection():
    # Direct spatial quadrature on each half, sampled real temporal tones.
    x, w = np.polynomial.legendre.leggauss(48)
    x = np.concatenate(((x+1)/4, (x+3)/4))
    apertures = np.array([np.r_[w, w], np.r_[w, -w]])/4
    modes = np.arange(17)
    basis = np.cos(np.pi*np.outer(x, modes))
    basis[:, 1:] *= np.sqrt(2)
    time = 2*np.pi*np.arange(32)/32
    orders = [0, 1, -1, 2, -2, 3]
    transfer = 1./(1+modes[None, :]+1j*np.arange(3)[:, None])
    gains = _project_motion(transfer, orders, 1.)
    # Use unnormalized cosines for the retained temperature coefficients.
    raw = np.cos(np.pi*np.outer(x, modes))
    for j in range(3):
        depth = np.zeros((3, len(modes), len(modes)))
        depth[j] = np.eye(len(modes))
        projected = _project_temperature(depth, orders, 0., np.zeros(3))
        phase = np.cos(j*time)*(1 if j == 0 else 2)
        measured = (apertures @ raw)[:, None, :]*np.fft.fft(phase, norm="forward")[orders, None]
        np.testing.assert_allclose(abs(measured), projected, atol=2e-14)
        depth *= 0
        tail = _project_temperature(depth, orders, 0., np.eye(3)[j])
        omitted = np.arange(17, 33, 2)
        profile = np.cos(np.pi*np.outer(x, omitted)) @ (np.sin(np.pi*omitted/2)/omitted**3)
        assert abs(apertures[1] @ profile) <= tail[1, 2*j, 0]
        assert (tail[0] == 0.).all()
        tone = np.exp(1j*j*time)*(1 if j == 0 else np.sqrt(2))
        response = np.real(tone[:, None]*transfer[j])
        amplitudes = np.fft.fft(response, norm="forward", axis=0)[orders]
        measured = np.linalg.norm((apertures @ basis)[:, None, :]*amplitudes, axis=2)
        assert np.all(measured <= gains+1e-14)
        np.testing.assert_allclose(measured[0, 2*j], gains[0, 2*j], atol=1e-14)
    np.testing.assert_allclose(gains[:, -1], 1/np.sqrt(2))


def check():
    check_projection()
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
    for row in (a, b):
        assert (row["common_projection"]["linear_phase"][1] == 0).all()
        bound = row["local_projection"]["error"]
        assert np.all(row["local_temperature"]["error"] <= bound)
        assert bound.shape == row["local"]["field"].shape
        assert np.all(bound <= row["local_alternatives"]["joint"][:, None, None])
    assert np.all(delta <= a["local_projection"]["error"]+b["local_projection"]["error"])
    assert np.all(delta <= a["local_temperature"]["error"]+b["local_temperature"]["error"])
    assert np.all(a["local_alternatives"]["joint"] < a["local"]["error"])


if __name__ == "__main__":
    check()
