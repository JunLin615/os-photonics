"""Uniform lower rise for absorption and front-only contradiction for confinement."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    for bits, n in ((96, 64), (96, 256), (160, 256)):
        with ctx.workprec(bits):
            for ratio in (".07", ".0725", ".075", ".08", ".085", ".09", ".0775", ".0825", ".0875", ".0925"):
                row = check(n, ratio, 2, refine=True, multiple=True, preheat=True,
                            coupled=True, steps=96, front=True)
                print(json.dumps(dict(bits=bits, segments=n, ratio=ratio, result=row)), flush=True)
