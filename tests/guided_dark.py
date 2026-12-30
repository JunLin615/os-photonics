"""Compare dark decay with an independent heat network at material corners."""
from itertools import product
from flint import arb
import numpy as np
from scipy.linalg import eigh_tridiagonal

from os_photonics.guided_dark import dark_bound


def network(n, scales):
    k, c, ks, cs, g, h = scales
    # Cell-centred thermal resistances and heat capacities.
    rf, rs = 101e-9*h/(1.5e-8*k*n), 100/(ks*n)
    capacity = np.repeat([101e-9*h*1e-8*1700000*c/n, 1e-6*cs/n], n)
    links = np.full(2*n-1, 1/rs)
    links[:n-1] = 1/rf
    links[n-1] = 1/(rf/2+10/g+rs/2)
    diagonal = np.r_[0, links]+np.r_[links, 2/rs]
    root = np.sqrt(capacity)
    rates, vectors = eigh_tridiagonal(diagonal/capacity, -links/(root[:-1]*root[1:]))
    assert min(rates) > 24000
    initial = vectors.T @ (root*20)
    source = vectors[:n].T @ (root[:n]*1e6)
    # 100 ns pulses ending at switch-off and every 50 microseconds
    # before it. Also check a steady source at the same mean.
    bursts = source*np.expm1(-rates*1e-7)/(rates*np.expm1(-rates*5e-5))
    steady = source*.002/rates
    for ns in (0, 100000, 250000, 500000):
        def peak(coeff):
            return np.max(np.abs((vectors @ (coeff*np.exp(-rates*ns/1e9)))/root))
        yield ns, peak(initial), max(peak(bursts), peak(steady))


def run():
    case = dict(target_uK=1000, radius_ppm=5000, thickness_ppm=5000,
                on_ns=100, window_ns=50000)
    limits = {}
    for ns in (0, 100000, 250000, 500000):
        for initial, peak in ((20000, 0), (0, 10**6), (20000, 10**6)):
            bounds = []
            for rate in (5000, 10000, 15000, 20000, 23000, 24000, 25000):
                data = dict(case, initial_mK=initial, peak_K_s=peak, rate_per_s=rate)
                row = dark_bound(**data, elapsed_ns=ns)
                if rate == 25000:
                    assert row["status"] == "unresolved_phase"
                    continue
                assert row["status"] == "bounded"
                assert float(arb(row["prefactor_K"])) <= float(arb(row["direct_prefactor_K"]))
                later = dark_bound(**data, elapsed_ns=row["sufficient_ns"])
                assert arb(later["residual_K"]) < arb(".001")
                bounds.append(float(arb(row["residual_K"])))
            limits[ns, initial, peak] = min(bounds)
    worst = -np.inf
    for n in (8, 16):
        for corner in product((.995, 1.005), repeat=6):
            for ns, a, b in network(n, corner):
                worst = max(worst, a-limits[ns, 20000, 0], b-limits[ns, 0, 10**6],
                            a+b-limits[ns, 20000, 10**6])
    assert worst <= 1e-7, worst
    print("maximum excess K", worst)
    tiny = dark_bound(**dict(data, initial_mK=1, peak_K_s=0, target_uK=1500,
                             rate_per_s=24000), elapsed_ns=0)
    assert tiny["sufficient_ns"] == 0
    for invalid in (dict(on_ns=50001), dict(bits=32), dict(initial_mK=True),
                    dict(rate_per_s=0), dict(radius_ppm=10**6)):
        try:
            dark_bound(**dict(data, **invalid), elapsed_ns=0)
        except ValueError:
            continue
        raise AssertionError(invalid)


if __name__ == "__main__":
    run()
