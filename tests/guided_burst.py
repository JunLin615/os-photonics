"""Impulse checks on the 16-cell thermal network, all 64 corners."""
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import ctx
import numpy as np
from os_photonics.guided_burst import _impulse, recovery

network = run_path(str(Path(__file__).with_name("guided_shift.py")))["network"]


def run():
    with ctx.workprec(96):
        direct, energy = map(float, _impulse(96))
    n = 16
    for corner in product((.995, 1.005), repeat=6):
        matrix, capacity = network(n, corner)
        root = np.sqrt(capacity)
        rates, vectors = np.linalg.eigh(matrix/root[:, None]/root)
        modes = vectors/root[:, None]
        for age in np.geomspace(1e-10, 1e-3, 29):
            kernel = (modes*np.exp(-age*rates)) @ modes[:n].T
            assert np.max(kernel) <= energy*np.exp(-22000*age)/age
            assert np.max(kernel @ capacity[:n]) <= direct*np.exp(-24000*age)
    args = dict(initial_mK=1000, peak_mW=600, rate_per_s=10000, window_ns=50000)
    off = recovery(**args, on_ns=0)
    assert off["status"] == "decay" and float(off["shifted_ratio"]) == 0
    assert recovery(**args, on_ns=10)["status"] == "decay"
    assert recovery(**args, on_ns=50000)["status"] == "unresolved"
    for bad in (-1, 50001, False):
        try:
            recovery(**args, on_ns=bad)
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    run()
