"""Witness nonuniform electric dissipation under a continuous lateral temperature bound."""
import numpy as np
from guided_smooth import setup, run
from os_photonics.guided_absorption_shape import shape_witness


if __name__ == "__main__":
    for ratio in (.1, .5):
        spec = setup(ratio, 128, 3)
        row = run(spec, 4096)
        settings = dict(**spec, modes=4096, power_W=row["power_W"], radius_K=.01,
                        phases=512, pump_strip=.1, intervals=8192)
        print(ratio, shape_witness(settings=settings, depths=np.linspace(0., 1., 17)), flush=True)
