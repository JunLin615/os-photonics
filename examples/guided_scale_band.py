"""Independent and equal errors in thermal conductivities and capacities."""
import json
from flint import ctx
from os_photonics.guided_scale_band import scaled_band


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ratio in (".075", ".08", ".0785", ".081"):
                for ppm in (1000, 5000, 10000):
                    for tied in (False, True):
                        row = scaled_band(ratio, radius_ppm=ppm, tied=tied)
                        print(json.dumps(dict(bits=bits, result=row)), flush=True)
