"""Rectangular pulse cases for the 13AC synthetic film."""
import json
from itertools import product
from os_photonics.guided_pulse_cycle import cycle

if __name__ == "__main__":
    for bits, n, power, on, rate, lag in product(
            (96, 160), (64, 256), (600, 1000, 2000), (10, 50, 100, 500, 50000),
            (10000, 20000), (0, 1, 5, 25, 250)):
        args = dict(period_ns=50000, on_ns=on, peak_mW=power, rate_per_s=rate,
                    lag_ns=lag, target_uK=1000, segments=n, bits=bits)
        print(json.dumps(dict(input=args, result=cycle(**args))))
