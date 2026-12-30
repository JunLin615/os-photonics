"""Independent thermal layers with a support clock chord."""
import json
from flint import ctx
from os_photonics.guided_layer_band import layer_band


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ppm, cases in ((5000, (".079", ".08", ".0805", ".081")),
                               (10000, (".0785",)), (7500, (".0795", ".08", ".0805"))):
                for ratio in cases:
                    row = layer_band(ratio, radius_ppm=ppm)
                    print(json.dumps(dict(bits=bits, result=row)), flush=True)
