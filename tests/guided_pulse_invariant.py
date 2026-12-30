"""Independent fixed optical sources through a periodic finite-volume network."""
from itertools import product
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.linalg import expm
from flint import arb

from os_photonics.guided_pulse_contact import invariant


def run():
    helper = run_path(str(Path(__file__).with_name("guided_pulse_cycle.py")))["helper"]
    n = 16
    matrix, capacity = helper("guided_shift", "network")(n, [1.]*6)
    absorbed = helper("guided_illuminated", "absorbed")
    a, b = (np.array(absorbed([t]*n, 1., [0j]*n)[::-1]) for t in (19., 20.))
    sources = np.zeros((2*n, 2))
    sources[:n] = np.column_stack((b, np.abs(a-b)))
    generator = np.zeros((2*n+2, 2*n+2))
    generator[:2*n, :2*n] = -matrix/capacity[:, None]
    generator[:2*n, 2*n:] = sources/capacity[:, None]
    transition = expm(generator[:2*n, :2*n]*50e-6)
    old, new = 0, 0
    for on, power in product((10, 50, 100, 500, 50000), (600, 1000, 2000)):
        row = invariant(peak_mW=power, on_ns=on, period_ns=50000)
        old += int(row["original"]["status"] == "unique_periodic")
        new += int(row["status"] == "unique_periodic")
        drive = expm(generator*on*1e-9)[:2*n, 2*n:]*power/1000
        end = np.linalg.solve(np.eye(2*n)-transition, drive)
        for i, key in enumerate(("temperature", "per_kelvin")):
            upper = row[key][-1]
            assert max(end[:, i]) <= float(arb(upper["stack_K"]))
            assert max(end[n:, i]) <= float(arb(upper["support_K"]))
    assert (old, new) == (6, 11)


if __name__ == "__main__":
    run()
