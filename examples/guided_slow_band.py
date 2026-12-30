"""Upper phase-speed ratios with bounded coefficient drift."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import slow_band


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ratio in (".075", ".08", ".0825", ".085", ".09", ".081", ".083", ".084"):
                for drift in (0, 1, 5):
                    result = slow_band(ratio, drift)
                    print(json.dumps(dict(bits=bits, result=result)), flush=True)
