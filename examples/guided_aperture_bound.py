"""Continuous feedback and coherent aperture errors, synthetic example."""
import numpy as np
from guided_smooth import setup, run
from os_photonics.guided_cycle import example
from os_photonics.guided_aperture_bound import aperture_bound


if __name__ == "__main__":
    data = example()
    for ratio in (.1, .5):
        spec = setup(ratio, 128, 3)
        row = run(spec, 4096)
        out = aperture_bound(**spec, modes=4096, power_W=row["power_W"], radius_K=.01, phases=512,
                             pump_strip=.1, intervals=8192, coating=data["coating"],
                             mechanics=data["mechanics"], samples=128, midpoints=8192,
                             orders=[1, -1, 2, -2], strip=.35, analytic_K=20.)
        print(ratio, out, flush=True)
        if out["status"] == "bounded":
            ok = out["error"][:, None, :] <= .01*abs(out["field"])+1e-11
            print("passes", ok, ok.sum(axis=2), flush=True)
