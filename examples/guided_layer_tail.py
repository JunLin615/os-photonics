"""Independent thermal box compared with the nominal ten modes."""
import json
from flint import arb, ctx
from os_photonics.guided_tail_modes import tail
from os_photonics.guided_layer_tail import layer_modes, layer_tail


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ppm in (0, 5000, 10000, 7500):
                try:
                    modes = layer_modes(bits, ppm)
                except ArithmeticError as exc:
                    print(json.dumps(dict(bits=bits, ppm=ppm, status="unresolved", reason=str(exc))))
                    continue
                for us in (1, 10, 100):
                    t = arb(us)/10**6
                    print(json.dumps(dict(bits=bits, ppm=ppm, elapsed_us=us,
                                          nominal=str(tail(t)), weight=str(modes[0][1]),
                                          upper=str(layer_tail(t, ppm).upper()))))
