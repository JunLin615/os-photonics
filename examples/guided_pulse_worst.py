"""Attainable extrema under an isolated support heating budget."""
from itertools import product
import json
from flint import arb, ctx
from os_photonics.guided_pulse_admittance import worst


if __name__ == "__main__":
    for bits, on, lag in product((96, 160), (10, 50, 100), (0, 1, 5, 25, 250, 50000)):
        args = dict(resistance_K_W=100, capacity_nJ_K=1000, peak_mW=1000,
                    window_ns=50000, on_ns=on, lag_ns=lag, bits=bits)
        with ctx.workprec(bits):
            row = worst(**args)
            verdict = {}
            for key in ("warming_K", "cooling_K", "absolute_K"):
                value = arb(row[key])
                verdict[key] = "within" if value <= 1 else "above" if value > 1 else "unresolved"
            print(json.dumps(dict(input=args, result=row, verdict=verdict)))
