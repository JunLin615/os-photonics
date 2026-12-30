"""Compare shifted Green bounds against finite-volume impulse columns."""
from itertools import product
from flint import arb
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_shift import recovery


def network(n, scales):
    k, c, ks, cs, g, h = scales
    rf, rs = 101e-9*h/(1.5e-8*k*n), 100/(ks*n)
    capacity = np.repeat([101e-9*h*1e-8*1700000*c/n, 1e-6*cs/n], n)
    links = np.full(2*n-1, 1/rs)
    links[:n-1] = 1/rf
    links[n-1] = 1/(rf/2+10/g+rs/2)
    diagonal = np.r_[0, links]+np.r_[links, 2/rs]
    matrix = np.diag(diagonal)-np.diag(links, 1)-np.diag(links, -1)
    return matrix, capacity


def transfer(scales, rate, base, slope, factor):
    # Forward state is (temperature, positive rearward flux).
    k, c, ks, cs, g, h = scales
    film = np.array([[0, -101*h/(15*k)], [rate*1.717e-9*h*c, 0]])
    support = np.array([[0, -100/ks], [rate*1e-6*cs, 0]])
    rear = expm(support) @ np.array([[1, -10/g], [0, 1]])
    bath = (rear @ expm(film))[0, 0]
    assert bath > 0 and 1/bath <= factor*(1+1e-9)+1e-9
    for y in (np.arange(16)+.5)/16:
        # Unit point source introduces a +1 flux jump. Set bath rise to zero.
        front = -(rear @ expm(film*y))[0, 1]/bath
        assert 0 < front <= (base+slope*y)*(1+1e-9)+1e-9


def run():
    failures = dict.fromkeys((8, 16, 32, 64), 0)
    worst = dict.fromkeys(failures, 0)
    args = dict(initial_mK=1000, peak_mW=300)
    for rate in (1000, 5000, 10000, 15000, 20000):
        row = recovery(**args, rate_per_s=rate)
        base, slope, factor = (float(arb(row[key])) for key in
                               ("base_K_W", "slope_K_W", "initial_factor"))
        for corner in product((.995, 1.005), repeat=6):
            transfer(corner, rate, base, slope, factor)
        for n in failures:
            limit = base+slope*(1-np.arange(n)/n)
            for corner in product((.995, 1.005), repeat=6):
                matrix, capacity = network(n, corner)
                inverse = np.linalg.inv(matrix-rate*np.diag(capacity))
                assert np.min(inverse) > 0
                assert np.all(inverse[:, :n] <= limit*(1+1e-9)+1e-9)
                # Solve with bath rise 1. The positive steady profile
                # dominates the shifted evolution from unit initial data.
                profile = inverse @ matrix.sum(axis=1)
                assert min(profile) >= 1-1e-9
                failures[n] += int(max(profile) > factor*(1+1e-9)+1e-9)
                worst[n] = max(worst[n], float(max(profile)/factor-1))
    print("FV unit bath profile excess counts and worst relative excess", failures, worst)
    assert failures == {8: 68, 16: 60, 32: 16, 64: 0}
    assert recovery(**args, rate_per_s=25000)["status"] == "unresolved"
    assert recovery(**args, rate_per_s=1000)["status"] == "decay"


if __name__ == "__main__":
    run()
