"""Arb replay of the synthetic continuous-film ramp comparisons."""
import json
from flint import ctx
from os_photonics.guided_ramp_arb import check


if __name__ == "__main__":
    ratios = (".04", ".05", ".08", ".03", ".02", ".01", ".005", ".001",
              ".015", ".025", ".035", ".045", ".0125", ".0225", ".0325", ".0425")
    for bits in (96, 160):
        with ctx.workprec(bits):
            for n in (64, 256):
                for ratio in (None, *ratios):
                    rows = [check(n, ratio, stop) for stop in range(5 if ratio else 1)]
                    print(json.dumps(dict(bits=bits, segments=n, ratio=ratio, rows=rows)), flush=True)
