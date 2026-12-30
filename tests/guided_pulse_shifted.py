"""Shifted finite-volume thermal response to fixed sublayer secants."""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_pulse_shifted import startup


def run():
    helper = run_path(str(Path(__file__).with_name("guided_pulse_cycle.py")))["helper"]
    n = 16
    matrix, capacity = helper("guided_shift", "network")(n, [1.]*6)
    absorbed = helper("guided_illuminated", "absorbed")
    a, b = (np.array(absorbed([t]*n, 1., [0j]*n)[::-1]) for t in (19., 20.))
    for rate, on, power in product((5000, 10000, 15000, 20000), (10, 50, 100, 500),
                                   (600, 1000, 2000)):
        generator = np.zeros((2*n+1, 2*n+1))
        generator[:-1, :-1] = np.eye(2*n)*rate-matrix/capacity[:, None]
        generator[:n, -1] = np.abs(a-b)*power*.001/capacity[:n]
        row = startup(period_ns=50000, on_ns=on, peak_mW=power, rate_per_s=rate,
                      target_uK=1000)
        if row["status"] == "unresolved":
            assert row["sufficient_cycles"] is None
            continue
        drive = expm(generator*on*1e-9)[:-1, -1]
        transition = expm(generator[:-1, :-1]*50e-6)
        end = np.linalg.solve(np.eye(2*n)-transition, drive)
        assert max(end) <= float(arb(row["shifted_ratio"]))
        if row["sufficient_cycles"] is not None:
            cycles = row["sufficient_cycles"]
            assert float(arb(row["startup_K"]))*np.exp(-cycles*rate*50e-6) <= .001
    assert startup(period_ns=10, on_ns=0, peak_mW=10, rate_per_s=10,
                   target_uK=1)["sufficient_cycles"] == 0


if __name__ == "__main__":
    run()
