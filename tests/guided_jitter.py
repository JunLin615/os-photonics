"""Sliding-window enumeration and alternating fixed-absorption heat train."""
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import arb
import numpy as np
from os_photonics.guided_jitter import _durations, _prefixes, compare


def windows():
    for period in range(1, 10):
        for on in range(period+1):
            for jitter in range((period-on)//2+1):
                occupied, lost, added = _durations(period, on, jitter)
                blocks = _prefixes(period, on, jitter)
                for shifts in product(range(-jitter, jitter+1), repeat=3):
                    active = {p*period+i+s for p, s in enumerate(shifts) for i in range(on)}
                    for k in range(period):
                        times = set(range(k, k+period))
                        nominal = {t for t in times if t % period < on}
                        assert len(active & times) <= occupied
                        assert len(nominal-active) <= lost
                        assert len((active & times)-nominal) <= added
                        groups = (active & times, nominal-active, (active & times)-nominal)
                        for group, (first, delay, second) in zip(groups, blocks):
                            for u in range(1, period+1):
                                prefix = sum(t >= k+period-u for t in group)
                                assert prefix <= min(first, u)+min(second, max(0, u-delay))


def run():
    windows()
    helper = run_path(str(Path(__file__).with_name("guided_pulse_cycle.py")))["helper"]
    n = 16
    matrix, capacity = helper("guided_shift", "network")(n, [1.]*6)
    root = np.sqrt(capacity)
    rates, modes = np.linalg.eigh(matrix/root[:, None]/root)
    flux = helper("guided_illuminated", "absorbed")([0.]*n, 1., [0j]*n)
    source = modes.T @ (np.r_[flux[::-1], np.zeros(n)]/root)/rates
    output = modes/root[:, None]
    period = 50000
    cases = [(600, 10), (600, 50), (600, 100), (1000, 10), (1000, 50), (2000, 10)]
    for (power, on), jitter, ppm, packed in product(
            cases, (0, 1, 2, 5), (0, 10000, 100000), (False, True)):
        row = compare(period_ns=period, on_ns=on, peak_mW=power, jitter_ns=jitter,
                      amplitude_ppm=ppm, packed=packed)
        if row["status"] != "unique_bounded":
            assert row["difference_K"] is None
            continue

        def pulse(t, repeat):
            t %= repeat
            end = (-np.expm1(-rates*on*1e-9))/(-np.expm1(-rates*repeat*1e-9))
            if t >= on:
                return end*np.exp(-rates*(t-on)*1e-9)
            return end*np.exp(-rates*(t+repeat-on)*1e-9)-np.expm1(-rates*t*1e-9)

        delta = ppm/1e6
        for anchor, edge, shift in product((0, period), (0, on), (0, jitter, -jitter)):
            t = anchor+edge+shift
            actual = ((1+delta)*pulse(t-jitter, 2*period)
                      + (1-delta)*pulse(t-period+jitter, 2*period))
            diff = output @ (source*(actual-pulse(t, period))*power*.001)
            assert max(abs(diff)) <= float(arb(row["difference_K"]))+1e-10


if __name__ == "__main__":
    run()
