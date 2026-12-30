"""Arbitrary bounded power error at any phase, with independent duration budgets."""
import json
from os_photonics.guided_thermal_report import example
from os_photonics.guided_disturbance import disturbance


if __name__ == "__main__":
    for f in (.2, .45, .5):
        data = dict(example("recovery"), peak_W=.6*f, cells=2048, phases=1024,
                    rates_per_s=[1000., 5000.], iterations=60, weight_steps=6,
                    errors=[[p, t] for p in (.0001, .001, .005) for t in (None, 1e-8, 1e-7)])
        del data["method"], data["source"]
        print(json.dumps(dict(fraction=f, result=disturbance(**data)), allow_nan=False), flush=True)
