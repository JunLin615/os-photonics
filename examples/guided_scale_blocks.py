"""Separate the gain and thermal clock pessimism by retaining conductivity blocks."""
import json
from flint import ctx
from os_photonics.guided_scale_band import partition


if __name__ == "__main__":
    for bits in (96, 160):
        ratios = (".08", ".081", ".079", ".0805", ".0785") if bits == 96 else (".08", ".0805")
        with ctx.workprec(bits):
            for ratio in ratios:
                ppm = 10000 if ratio == ".0785" else 5000
                row = partition(ratio, radius_ppm=ppm, pieces=4)
                print(json.dumps(dict(bits=bits, ratio=ratio, result=row)), flush=True)
