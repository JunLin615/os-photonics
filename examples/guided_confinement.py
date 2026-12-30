"""Check continued confinement without assuming a periodic initial state."""
import json
from os_photonics.guided_confinement import confinement
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    for n in (512, 2048):
        for f, mW in ((.45, 3), (.45, 4), (.45, 5), (.45, 0), (.5, 0), (.5, -1)):
            data = dict(example("weighted"), cells=n, phases=n//2, tail_K=1e-5,
                        incident_W=.6+mW/1000, peak_W=.6*f, rates_per_s=[1000., 5000., 10000.])
            del data["source"], data["method"]
            print(json.dumps(dict(cells=n, fraction=f, bias_mW=mW, result=confinement(**data)),
                             allow_nan=False), flush=True)
