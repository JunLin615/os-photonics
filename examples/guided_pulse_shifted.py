"""Startup of periodic solutions under a common drive."""
from itertools import product
import json
from os_photonics.guided_pulse_shifted import startup

if __name__ == "__main__":
    for bits, n, power, on, rate in product((96, 160), (64, 256), (600, 1000, 2000),
                                            (10, 50, 100, 500, 50000),
                                            (5000, 10000, 15000, 20000)):
        args = dict(bits=bits, segments=n, peak_mW=power, on_ns=on, period_ns=50000,
                    rate_per_s=rate, target_uK=1000)
        print(json.dumps(dict(input=args, result=startup(**args))))
