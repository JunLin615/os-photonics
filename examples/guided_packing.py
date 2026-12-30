"""Independent pulse timing and amplitude errors within each period."""
from itertools import product
import json
from os_photonics.guided_jitter import compare

if __name__ == "__main__":
    cases = [(600, 10), (600, 50), (600, 100), (1000, 10), (1000, 50), (2000, 10)]
    for bits, n, (power, on), jitter, ppm in product(
            (96, 160), (64, 256), cases, (0, 1, 2, 5), (0, 10000, 100000)):
        args = dict(period_ns=50000, on_ns=on, peak_mW=power, jitter_ns=jitter,
                    amplitude_ppm=ppm, segments=n, bits=bits)
        print(json.dumps(dict(input=args, original=compare(**args), result=compare(**args, packed=True))))
