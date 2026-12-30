"""Existence and common-drive recovery in a continuous synthetic film."""
import json
from itertools import product
from os_photonics.guided_illuminated import existence


if __name__ == "__main__":
    for bits, n, initial, power, rate in product((96, 160), (64, 256), (1000, 5000),
                                                 range(0, 601, 100), (1000, 5000, 10000, 15000, 20000)):
        case = dict(bits=bits, segments=n, initial_mK=initial, peak_mW=power, rate_per_s=rate)
        print(json.dumps(dict(input=case, result=existence(**case))))
