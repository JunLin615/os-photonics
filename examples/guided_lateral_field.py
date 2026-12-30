"""Full-aperture and half-difference sidebands of a laterally driven strip model."""
import numpy as np
from os_photonics.guided_lateral import lateral_cycle, strip_bands
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(ratio):
    data = example()
    spec = case(8, .2)
    spec.pop("incident_W")
    hz = ratio*1e3**.5/4e-4

    def run(n, m):
        dc = .2/n*(1+.5*np.repeat([1., -1.], n//2))
        r = lateral_cycle(**spec, incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=hz,
                          modes=m, order=12, phases=64)
        assert r["status"] == "computed"
        v = strip_bands(thermal=spec["thermal"], power_W=r["power_W"], length_m=1e-4,
                        frequency_Hz=hz, modes=m, bath_K=300., coating=data["coating"],
                        mechanics=data["mechanics"], samples=64, orders=[1, -1, 2, -2])
        assert v["status"] == "computed"
        weights = np.array([np.ones(n), np.repeat([1., -1.], n//2)])/n
        return np.array([weights @ v[k].T for k in ("total", "change", "common_total", "common_change")])
    ref = run(32, 256)
    print("ratio", ratio, "reference", ref[:2])
    resolved = abs(run(16, 256)[:2]-ref[:2]) <= .005*abs(ref[:2])+1e-11
    print("resolved", resolved, resolved.sum(axis=2))
    for n, m in ((4, 32), (8, 64), (16, 128), (32, 256)):
        field = run(n, m) if n < 32 else ref
        for label, rows in (("local", field[:2]), ("common", field[2:])):
            delta = rows-ref[:2]
            passed = resolved & (abs(delta) <= .01*abs(ref[:2])+1e-11)
            print(n, label, "delta", delta, "counts", passed.sum(axis=2))


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
