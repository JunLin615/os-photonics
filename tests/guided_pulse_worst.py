"""Exhaust finite histories and check actual pulse extrema by rear images."""
from itertools import product
from math import fsum
from pathlib import Path
from runpy import run_path
from flint import arb, ctx
from os_photonics.guided_pulse_admittance import worst

step = run_path(str(Path(__file__).with_name("guided_pulse_admittance.py")))["step"]


def histories():
    # Three periods of history, newest first, no input before that.
    for window in (2, 3, 4):
        length = 3*window
        g = [step(1000*(i+1))-step(1000*i) for i in range(length)]
        for on in range(window+1):
            allowed = [x for x in product((0, 1), repeat=length)
                       if all(sum(x[i:i+window]) <= on for i in range(length-window+1))]
            for lag in range(window+1):
                def changes(x):
                    now = sum(a*b for a, b in zip(x, g))
                    past = sum(a*b for a, b in zip(x[lag:], g))
                    return now, now-past, past-now

                maxima = tuple(map(max, zip(*(changes(x) for x in allowed))))
                peak = [i % window < on for i in range(length)]
                warm = [i < min(on, lag) for i in range(length)]
                cool = [i >= lag and peak[i-lag] for i in range(length)]
                for j, witness in enumerate((peak, warm, cool)):
                    assert abs(maxima[j]-changes(witness)[j]) < 1e-12


def run():
    histories()
    with ctx.workprec(192):
        for on, lag in product((10, 50, 100), (0, 1, 5, 25, 250, 50000)):
            case = dict(resistance_K_W=100, capacity_nJ_K=1000, peak_mW=1000,
                        window_ns=50000, on_ns=on, lag_ns=lag)
            rows = [worst(**case, bits=b) for b in (96, 160)]

            def train(delay):
                return fsum(step(t+on)-step(t) for t in range(delay, delay+33*50000, 50000))

            values = dict(peak_K=train(0), warming_K=step(min(on, lag)),
                          cooling_K=train(0)-train(lag))
            values["absolute_K"] = max(values["warming_K"], values["cooling_K"])
            for key, expected in values.items():
                a, b = (arb(row[key]) for row in rows)
                assert a.overlaps(b)
                for ball in (a, b):
                    assert 2*ball.rad() <= arb("1e-6")
                    assert abs(float(ball)-expected) < 1e-9
            assert rows[0]["absolute_K"] == rows[0]["warming_K"]


if __name__ == "__main__":
    run()
