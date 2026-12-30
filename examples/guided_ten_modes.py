"""Verified ten-mode thermal envelope, with and without a prior period."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    ratios = (".04", ".045", ".0475", ".05", ".08", ".055", ".06", ".065",
              ".07", ".075", ".0525", ".0625", ".0725")
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ratio in (None, *ratios):
                for warm in ((False, True) if ratio else (False,)):
                    rows = [check(256, ratio, j, refine=True, multiple=True, preheat=warm)
                            for j in range(5 if ratio else 1)]
                    print(json.dumps(dict(bits=bits, ratio=ratio, preheat=warm, rows=rows)), flush=True)
