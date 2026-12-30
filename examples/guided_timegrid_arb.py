"""Couple real and imaginary index errors and refine the time steps."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    for bits, n in ((96, 64), (96, 256), (160, 256)):
        with ctx.workprec(bits):
            for ratio in (".07", ".0725", ".075", ".08", ".085", ".09"):
                for steps in ((24, 48, 96) if bits == 96 else (96,)):
                    row = check(n, ratio, 2, refine=True, multiple=True, preheat=True,
                                coupled=True, steps=steps)
                    print(json.dumps(dict(bits=bits, segments=n, ratio=ratio, steps=steps, result=row)),
                          flush=True)
