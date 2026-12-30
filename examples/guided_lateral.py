"""Same total pump watts with and without lateral feedback."""
import numpy as np
from os_photonics.guided_lateral import lateral_cycle
from os_photonics.guided_periodic import periodic
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(power):
    data = example()
    spec = case(8, power)
    spec.pop("incident_W")
    hz = .1*1e3**.5/4e-4
    uniform = periodic(**spec, **data["mechanics"], incident_W=power, peak_W=power*.2,
                       frequency_Hz=hz, order=12, phases=64, coating=data["coating"])

    def run(n, m, split, independent=False):
        dc = power/n*(1+split*np.repeat([1., -1.], n//2))
        r = lateral_cycle(**spec, incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=hz,
                          modes=m, order=12, phases=64, independent=independent)
        print(power, n, m, split, independent, r["status"], r.get("interval_K"))
        if r["status"] == "computed":
            watts = r["power_W"].sum(axis=2)
            return np.array([watts.sum(axis=1), watts[:, :n//2].sum(axis=1)-watts[:, n//2:].sum(axis=1)])
    flat = run(4, 32, 0.)
    if uniform["status"] == "computed" and flat is not None:
        np.testing.assert_allclose(flat[0], uniform["power_W"].sum(axis=1), atol=1e-11, rtol=0.)
        np.testing.assert_allclose(flat[1], 0., atol=1e-14)
    coarse, mid, fine = [run(n, 8*n, .5) for n in (4, 8, 16)]
    ref = run(16, 256, .5)
    reverse = run(16, 256, -.5)
    isolated = run(16, 256, .5, True)
    common = run(16, 0, .5)
    if ref is None:
        return
    np.testing.assert_allclose(ref, reverse*[[1], [-1]], atol=1e-13, rtol=0.)
    for label, row, tol in (("modes", fine, .005), ("8 strips", mid, .005), ("4 strips", coarse, .005),
                            ("uniform", flat, .01), ("common temperature", common, .01), ("independent", isolated, .01)):
        if row is not None:
            delta = row[:, 1:3]-ref[:, 1:3]
            print(label, delta, abs(delta) <= tol*abs(ref[:, 1:3])+1e-10)


if __name__ == "__main__":
    study(.2)
    study(.6)
