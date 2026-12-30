"""Shared conductivity and capacity scale interval with two endpoint quotients."""
import json
from flint import ctx
from os_photonics.guided_scale_chord import chord_band


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ppm, cases in ((5000, (".079", ".08", ".0805", ".081")),
                               (10000, (".0785",)), (7500, (".0795", ".08", ".0805"))):
                for ratio in cases:
                    row = chord_band(ratio, radius_ppm=ppm)
                    print(json.dumps(dict(bits=bits, result=row)), flush=True)
