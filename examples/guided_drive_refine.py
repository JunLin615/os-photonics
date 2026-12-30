"""Adaptive closed covers for uncertain peak and mean power."""
import json
from os_photonics.guided_thermal_report import example, assess


if __name__ == "__main__":
    for fraction in (.45, .5):
        data = dict(example("region"), peak_W=.6*fraction, cells=2048, phases=1024,
                    interpolate=True, moment=True, bisections=12, amplitude_scale=.2)
        print(json.dumps(assess(**data), allow_nan=False), flush=True)
