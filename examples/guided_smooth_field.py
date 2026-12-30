"""Compare synthetic signed coherent readouts at uniform aperture midpoints."""
import numpy as np
from guided_smooth import setup, run
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import strip_bands


def study(ratio):
    data = example()
    def model(n, modes, degree):
        spec = setup(ratio, n, degree)
        row = run(spec, modes)
        def read(count, samples):
            v = strip_bands(**{k: spec[k] for k in ("thermal", "length_m", "frequency_Hz", "bath_K", "edges")},
                            modes=modes, power_W=row["power_W"], coating=data["coating"],
                            mechanics=data["mechanics"], samples=samples, orders=[1, -1, 2, -2],
                            midpoints=count)
            assert v["status"] == "computed"
            width = count or n
            w = np.array([np.ones(width), np.repeat([1., -1.], width//2)])/width
            return np.array([w @ v[k].T for k in ("total", "change", "common_total", "common_change")])
        return read
    fine = model(128, 4096, 3)
    ref = fine(8192, 128)
    print(ratio, "reference", ref[:2])
    resolved = np.ones(ref[:2].shape, bool)
    for count, samples in ((4096, 64), (8192, 64), (4096, 128)):
        delta = abs(fine(count, samples)[:2]-ref[:2])
        resolved &= delta <= .005*abs(ref[:2])+1e-11
        print(count, samples, delta.max(), resolved.sum(axis=2))
    for label, v in (("original", model(32, 256, 1)(None, 64)),
                     ("16", model(16, 1024, 3)(4096, 64)),
                     ("64", model(64, 2048, 3)(4096, 64)), ("128", ref)):
        for kind, field in (("local", v[:2]), ("common", v[2:])):
            delta = field-ref[:2]
            ok = resolved & (abs(delta) <= .01*abs(ref[:2])+1e-11)
            print(label, kind, delta, ok.sum(axis=2), flush=True)


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
