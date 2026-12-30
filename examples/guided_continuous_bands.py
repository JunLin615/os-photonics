"""Continuous probe integral of a discrete periodic thermal model."""
import numpy as np
from guided_smooth import setup
from os_photonics.guided_cycle import example
from os_photonics.guided_moment_bands import feedback_bands


if __name__ == "__main__":
    data = example()
    for ratio in (.1, .5):
        for degree in (4, 8):
            spec = dict(**setup(ratio, 16, 3), modes=1024, phases=64, order=12,
                        steps=200, tolerance_K=1e-10, radius_K=1e-5, degree=degree,
                        coating=data["coating"], mechanics=data["mechanics"],
                        samples=128, orders=[1, -1, 2, -2])
            old = feedback_bands(**spec, midpoints=2048)["local"]["field"]
            for n in (2048, 8192):
                v = feedback_bands(**spec, midpoints=n, strips=(.35, 4/1024))
                print(ratio, degree, n, v["status"], flush=True)
                if v["status"] != "bounded":
                    continue
                field = v["local"]["field"]
                error = v["local"]["error"][:, None, None]
                limit = .01*abs(field)+1e-11
                print("quadrature", v["local_quadrature"], "midpoint change", abs(field-old).max())
                print("local", v["local"]["error"], (error <= limit).sum(axis=2))
                delta = abs(v["common"]["field"]-field)
                margin = error+v["common"]["error"][:, None, None]
                print("common passes", (delta+margin <= limit).sum(axis=2),
                      "excluded", (delta-margin > limit).sum(axis=2), flush=True)
