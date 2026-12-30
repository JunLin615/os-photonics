"""Separate index and motion changes caused by through-depth redistribution."""
import numpy as np
from guided_smooth import setup
from guided_moment_cycle import model, reference
from os_photonics.guided_lateral import modal_bands
from os_photonics.guided_cycle import example


def study(ratio):
    spec = setup(ratio, 16, 3)
    data = example()
    size = 2048
    weights = np.array([np.ones(size), np.repeat([1., -1.], size//2)])/size

    def read(row, motion=None):
        if motion is None:
            motion = row
        v = modal_bands(thermal=spec["thermal"], length_m=spec["length_m"], frequency_Hz=spec["frequency_Hz"],
                        cosine_K=row["cosine_K"], support_W=motion["support_W"], bath_K=300.,
                        coating=data["coating"], mechanics=data["mechanics"], samples=128,
                        orders=[1, -1, 2, -2], midpoints=size)
        assert v["status"] == "computed"
        return np.array([weights @ v[k].T for k in ("total", "change", "common_total", "common_change")])

    ref = read(reference(spec, 32, True, True))[:2]
    delta = read(reference(spec, 16, True, True))[:2]-ref
    good = abs(delta) <= .005*abs(ref)+1e-11
    print(ratio, "reference", ref, "resolution", abs(delta).max(), good.sum(axis=2), flush=True)
    base = model(spec, 8)
    value = read(base)[:2]
    for degree in (None, 2, 4, 8):
        row = model(spec, degree) if degree != 8 else base
        all_fields = read(row)
        for label, field in (("local", all_fields[:2]), ("common", all_fields[2:])):
            ok = good & (abs(field-ref) <= .01*abs(ref)+1e-11)
            print(degree, label, ok.sum(axis=2))
        changed = read(row, base)[:2]
        for label, term in (("index", changed-value), ("path", all_fields[:2]-changed),
                            ("combined", all_fields[:2]-value)):
            print(degree, label, abs(term).max(axis=2), flush=True)


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
