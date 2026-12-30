"""Finite-grid coherent errors from the exact depth feedback model."""
import numpy as np
from guided_smooth import setup
from os_photonics.guided_cycle import example
from os_photonics.guided_moment_bands import feedback_bands


if __name__ == "__main__":
    data = example()
    for ratio in (.1, .5):
        for degree in (2, 4, 8):
            v = feedback_bands(**setup(ratio, 16, 3), modes=1024, phases=64, order=12,
                               steps=200, tolerance_K=1e-10, radius_K=1e-5, degree=degree,
                               coating=data["coating"], mechanics=data["mechanics"],
                               midpoints=2048, samples=128, orders=[1, -1, 2, -2])
            print(ratio, degree, v["status"], flush=True)
            if v["status"] != "bounded":
                continue
            field = v["local"]["field"]
            error = v["local"]["error"][:, None, None]
            limit = .01*abs(field)+1e-11
            print("local", v["local"]["error"], (error <= limit).sum(axis=2))
            delta = abs(v["common"]["field"]-field)
            margin = error+v["common"]["error"][:, None, None]
            print("common passes", (delta+margin <= limit).sum(axis=2),
                  "excluded", (delta-margin > limit).sum(axis=2), flush=True)
