"""Finite confinement tests on the earlier low frequencies and slower drives."""
import json
from os_photonics.guided_confinement import confinement
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    for n in (512, 2048):
        for factor in (.04, .05, .08, .03, .02, .01, .005, .001):
            data = dict(example("weighted"), cells=n, phases=n//2, tail_K=1e-5,
                        frequency_Hz=factor*1000**.5/4e-4, rates_per_s=[1000., 5000., 10000.])
            del data["source"], data["method"]
            print(json.dumps(dict(cells=n, factor=factor, result=confinement(**data)),
                             allow_nan=False), flush=True)
