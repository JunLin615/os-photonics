"""Piecewise optical Green control, including the unresolved low-frequency cases."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    for bits, n in ((96, 64), (96, 256), (160, 256)):
        with ctx.workprec(bits):
            for ratio in (None, ".04", ".045", ".05", ".08", ".0425", ".02", ".035", ".0375", ".0475"):
                rows = [check(n, ratio, j, refine=True) for j in range(5 if ratio else 1)]
                print(json.dumps(dict(bits=bits, segments=n, ratio=ratio, rows=rows)), flush=True)
