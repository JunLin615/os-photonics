"""Compare local and full-domain periodic uniqueness for synthetic pulse trains."""
from itertools import product
import json
from os_photonics.guided_pulse_box import test_box

if __name__ == "__main__":
    for bits, n, limit, power, on in product((96, 160), (64, 256), range(1, 21),
                                             (600, 1000, 2000), (10, 50, 100, 500, 50000)):
        args = dict(bits=bits, segments=n, peak_mW=power, on_ns=on, period_ns=50000,
                    ceiling_K=limit)
        print(json.dumps(dict(input=args, result=test_box(**args))))
