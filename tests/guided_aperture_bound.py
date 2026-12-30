"""All-mode motion domination and direct fine-grid checks."""
import numpy as np
from os_photonics.guided_aperture_bound import aperture_bound, _motion
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import strip_bands, strip_opd


def check():
    data = example()
    pump = dict(data["pump"], dn_dK=0., dk_dK=0.)
    loss = pump_jacobian(**pump, temperature_K=[300., 300.])[0]
    dc = np.array([.04, .06])
    ac = np.array([.01, -.02])
    q = np.array([dc, ac/2])[:, :, None]*loss
    shared = dict(thermal=dict(data["thermal"], count=2), frequency_Hz=1e5, length_m=1e-4,
                  modes=128, edges=[0., .3, 1.], power_W=q, mechanics=data["mechanics"])
    factor, tail = _motion(**shared)
    settings = dict(shared, coating=data["coating"], samples=64, midpoints=128,
                    orders=[1, -1, 2, -2], bath_K=300.)
    test = aperture_bound(**settings, pump=pump, incident_W=dc, peak_W=ac, radius_K=1.,
                          phases=512, intervals=512, pump_strip=.1, analytic_K=20., strip=.45)
    assert test["status"] == "bounded"
    ref = strip_bands(**dict(settings, modes=1024, midpoints=1024, samples=128))
    w = np.array([np.ones(1024), np.repeat([1., -1.], 512)])/1024
    expected = np.array([w @ ref[k].T for k in ("total", "change")])
    assert np.all(abs(test["field"]-expected) <= test["error"][:, None, :])
    path = strip_opd(**{k: v for k, v in dict(shared, modes=1024).items() if k != "mechanics"},
                     **data["mechanics"], cosine=True)
    def norm(a):
        s = abs(a)**2
        return np.sqrt(s[0].sum()+2*s[1:].sum())
    path[:, 1:] /= np.sqrt(2.)
    assert 0 < norm(path[:, 129:]) <= tail
    assert norm(path) <= factor*sum(norm(a/np.sqrt([.3, .7])) for a in q.transpose(2, 0, 1))


if __name__ == "__main__":
    check()
