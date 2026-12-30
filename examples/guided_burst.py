"""Duty-limited recovery of a synthetic film."""
from itertools import product
import json
from os_photonics.guided_burst import recovery

if __name__ == "__main__":
    for bits, n, initial, power, rate, on in product(
            (96, 160), (64, 256), (1000, 5000), (600, 1000, 2000),
            (10000, 20000), (10, 50, 100, 500, 50000)):
        case = dict(bits=bits, segments=n, initial_mK=initial, peak_mW=power,
                    rate_per_s=rate, on_ns=on, window_ns=50000)
        print(json.dumps(dict(input=case, result=recovery(**case))))
