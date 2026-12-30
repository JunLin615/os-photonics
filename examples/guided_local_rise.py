"""Use depth-specific absorption lower bounds under three drifting coefficients."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import slow_band


if __name__ == "__main__":
    for bits, n in ((96, 64), (96, 256), (160, 256)):
        with ctx.workprec(bits):
            for ratio in (".078", ".079", ".08", ".0805", ".081", ".0825", ".0795", ".0815", ".083"):
                result = slow_band(ratio, 5, segments=n, drift_shape="box", local=True)
                print(json.dumps(dict(bits=bits, result=result)), flush=True)
