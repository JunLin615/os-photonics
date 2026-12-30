"""Joint box and Euclidean budgets on drift in mean and both quadratures."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import slow_band


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ratio in (".075", ".08", ".081", ".0825", ".076", ".078", ".079", ".0805"):
                for shape in ("box", "ball"):
                    result = slow_band(ratio, 5, drift_shape=shape)
                    print(json.dumps(dict(bits=bits, result=result)), flush=True)
