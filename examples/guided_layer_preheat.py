"""Update optical absorption throughout the preceding cycle using a global power floor."""
import json
from flint import ctx
from os_photonics.guided_layer_band import layer_band


if __name__ == "__main__":
    for bits, parts in ((96, 4), (96, 16), (160, 16)):
        with ctx.workprec(bits):
            for ppm, cases in ((5000, (".0805", ".081")), (7500, (".08", ".0805"))):
                for ratio in cases:
                    row = layer_band(ratio, radius_ppm=ppm, preheat=parts)
                    print(json.dumps(dict(bits=bits, result=row)), flush=True)
