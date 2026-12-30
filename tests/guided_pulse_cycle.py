"""Constant-absorption pulse comparison for the synthetic thermal column."""
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import arb
import numpy as np
from os_photonics.guided_pulse_cycle import cycle


def helper(file, name):
    return run_path(str(Path(__file__).with_name(file+".py")))[name]


def run():
    n = 16
    matrix, capacity = helper("guided_shift", "network")(n, [1.]*6)
    root = np.sqrt(capacity)
    rates, modes = np.linalg.eigh(matrix/root[:, None]/root)
    flux = helper("guided_illuminated", "absorbed")([0.]*n, 1., [0j]*n)
    source = modes.T @ (np.r_[flux[::-1], np.zeros(n)]/root)/rates
    output = modes/root[:, None]
    period = 50000

    def decay(ns):
        return np.exp(-rates*(ns*1e-9))

    for power, on in product((600, 1000, 2000), (10, 50, 100, 500, 50000)):
        steady = power*.001*source
        end = steady*(-np.expm1(-rates*on*1e-9))/(-np.expm1(-rates*period*1e-9))
        start = end*decay(period-on)

        def temperature(t):
            t %= period
            if t < on:
                return output @ (steady+(start-steady)*decay(t))
            return output @ (end*decay(t-on))

        for rate, lag in product((10000, 20000), (0, 1, 5, 25, 250)):
            case = dict(period_ns=period, peak_mW=power, on_ns=on, lag_ns=lag,
                        rate_per_s=rate, target_uK=1000)
            row = cycle(**case)
            assert cycle(**dict(case, lag_ns=-lag)) == row
            if row["status"] != "unique_periodic":
                assert row["sufficient_cycles"] is None
                continue
            assert max(output @ end) <= float(arb(row["rise_K"]))
            for t in (0, on, lag, lag+on, on//2, period//2):
                diff = max(abs(temperature(t)-temperature(t-lag)))
                assert diff <= float(arb(row["phase_K"]))+1e-10
            count = row["sufficient_cycles"]
            if count is not None:
                assert max(abs(output @ (start*decay(count*period)))) <= .001
    idle = cycle(**dict(case, on_ns=0))
    assert idle["sufficient_cycles"] == 0
    const = cycle(**dict(case, peak_mW=50))
    assert float(arb(const["phase_K"])) == 0
    assert cycle(**dict(case, peak_mW=50, rate_per_s=22000))["sufficient_cycles"] is None


if __name__ == "__main__":
    run()
