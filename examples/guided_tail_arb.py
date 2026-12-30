"""Two decays with positive combined comparison at the start and the bath."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    for bits in (96, 160):
        with ctx.workprec(bits):
            for ratio in (None, ".04", ".045", ".0475", ".05", ".08", ".055", ".06", ".065", ".07", ".075"):
                rows = [check(256, ratio, j, refine=True, paired=True) for j in range(5 if ratio else 1)]
                print(json.dumps(dict(bits=bits, segments=256, ratio=ratio, rows=rows)), flush=True)
