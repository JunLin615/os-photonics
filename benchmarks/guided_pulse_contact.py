"""Contact energy bounds against the independent nonlinear pulse network."""
import json
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb
from os_photonics.guided_pulse_contact import compare
from os_photonics.guided_pulse_cycle import cycle

support = run_path(str(Path(__file__).with_name("guided_pulse_substrate.py")))


def check(power, on, n, m):
    snapshots = []
    limits = {lag: cycle(period_ns=50000, peak_mW=power, on_ns=on, lag_ns=lag,
                         target_uK=1000, rate_per_s=20000, segments=256, bits=160)
              for lag in (1, 5)}
    network = support["column"](n, m, 2)
    support["original"]["trial"](power, on, n, 16, limits, "block", network, snapshots)
    half = 50/m**2
    resistance = 101/(30*n)+10+half
    interface = max(float(x[n]+half*(x[n-1]-x[n])/resistance) for x in snapshots)
    return interface, max(float(max(x)) for x in snapshots)


if __name__ == "__main__":
    for power, on in ((600, 10), (600, 50), (600, 100), (1000, 10), (1000, 50), (2000, 10)):
        samples = [check(power, on, 32, m) for m in (32, 64)]
        for bits, n in product((96, 160), (64, 256)):
            result = compare(peak_mW=power, on_ns=on, period_ns=50000, bits=bits, segments=n)
            last = result["history"][-1]
            limits = [float(arb(last[key])) for key in ("support_K", "stack_K")]
            passed = all(x <= y for sample in samples for x, y in zip(sample, limits))
            print(json.dumps(dict(power_mW=power, on_ns=on, bits=bits, segments=n,
                                  limits=result, samples=samples, passed=passed)))
