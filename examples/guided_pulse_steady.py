"""Constant-drive exclusions and uniqueness for the 13AC synthetic film."""
from itertools import product
import json
from os_photonics.guided_pulse_steady import envelope

if __name__ == "__main__":
    for bits, n, power in product((96, 160), (64, 256), (600, 1000, 2000, 400, 500, 700, 800, 900)):
        case = dict(bits=bits, segments=n, peak_mW=power)
        print(json.dumps(dict(input=case, result=envelope(**case))))
