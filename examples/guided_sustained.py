"""A bounded constant or sinusoidal error on a synthetic periodic film drive."""
from functools import lru_cache
import json
from math import cos, hypot, pi, sin
from os_photonics.guided_thermal_report import assess, example


@lru_cache(None)
def run(cells, mean, peak):
    return assess(**dict(example("weighted"), peak_W=peak, incident_W=mean,
                         cells=cells, phases=cells//2, interpolate=True, moment=True))


def errors(fraction):
    for mW in (range(-5, 6) if fraction == .45 else (-5, 0, 5)):
        yield mW/1000, 0., 0., "dc"
    for j in (0, 2, 4, 6, 1, 3):
        yield 0., .005*cos(j*pi/4), -.005*sin(j*pi/4), "held" if j % 2 else "harmonic"


if __name__ == "__main__":
    for cells in (512, 2048):
        for fraction in (.2, .45, .5):
            for offset, x, y, group in errors(fraction):
                peak = hypot(.6*fraction+x, y)
                row = run(cells, .6+offset, peak)
                print(json.dumps(dict(cells=cells, fraction=fraction, group=group,
                                      error_W=[offset, x, y], amplitude_W=peak,
                                      status=row["status"], physical_K=row["physical_front_peak_K"],
                                      inner_K=row.get("inner_margin_K"), outer_K=row.get("outer_margin_K")),
                                 allow_nan=False), flush=True)
