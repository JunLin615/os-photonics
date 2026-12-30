"""All 15D trains checked with the contact energy envelopes."""
from itertools import product
import json
from os_photonics.guided_pulse_contact import invariant

if __name__ == "__main__":
    for bits, n, power, on in product((96, 160), (64, 256), (600, 1000, 2000),
                                      (10, 50, 100, 500, 50000)):
        args = dict(bits=bits, segments=n, peak_mW=power, on_ns=on, period_ns=50000)
        print(json.dumps(dict(input=args, result=invariant(**args))))
