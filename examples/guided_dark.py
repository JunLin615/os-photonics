"""Passive film relaxation and worst sliding-window exponential weights."""
import json
from os_photonics.guided_dark import dark_bound


if __name__ == "__main__":
    for bits in (96, 160):
        for initial, peak in ((20000, 0), (0, 10**6), (20000, 10**6)):
            for rate in (5000, 10000, 15000, 20000, 23000, 24000, 25000):
                for ns in (0, 100000, 250000, 500000):
                    case = dict(initial_mK=initial, rate_per_s=rate, elapsed_ns=ns, bits=bits,
                                target_uK=1000, radius_ppm=5000, thickness_ppm=5000,
                                peak_K_s=peak, on_ns=100, window_ns=50000)
                    print(json.dumps(dict(input=case, result=dark_bound(**case))))
