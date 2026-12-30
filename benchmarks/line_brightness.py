"""Interchange under correlated brightness drift. #1110 comment 8232460512."""
from pathlib import Path
import sys
import json
import numpy as np
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import rows


def study(error=None):
    rng = np.random.default_rng(61536)
    sign = (-1.)**np.arange(8)
    ratio = 1+2e-4*sign
    gain = np.array([[1., 1.000001], [1., .999999]])

    def modes(frame, n):
        dark = n*np.array([[2, 3], [2, 3]])*1e-4

        def acquire(p, q):
            signal = 3e11*gain*np.stack([p, q], axis=1)[:, None, :]
            return rng.poisson(signal+dark).tolist(), rng.poisson(dark, (8, 2, 2)).tolist()

        a, b = acquire(np.ones(8), ratio)
        for drift in (1, -1):
            factor = 1+.5*sign*drift
            actual = factor if error is None or error == "1e-5" else factor*(1+sign*float(error))
            c, d = acquire(actual*ratio, actual)
            if error is not None:
                for method in ("weighted", "split_bound"):
                    ref = dict(stable_gain=True, counts=a, dark_counts=b, swapped_counts=c,
                               swapped_dark_counts=d, exact_exchange=True, method=method,
                               brightness=list(map(str, factor)), brightness_error=error)
                    power = dict(frame["power"], contrast=True, efficiency_error="1e-5", reference=ref)
                    yield method+str(drift), dict(frame, power=power)
                continue
            common = dict(stable_gain=True, counts=a, dark_counts=b, swapped_counts=c,
                          swapped_dark_counts=d)
            for mode in ("aggregate", "paired", "weighted", "uncertain"):
                ref = dict(common, reciprocity_error=0)
                if mode != "aggregate":
                    ref = dict(common, exact_exchange=True, method="paired")
                if mode in ("weighted", "uncertain"):
                    ref.update(method="weighted", brightness=list(map(str, factor)),
                               brightness_error=0 if mode == "weighted" else "1e-5")
                power = dict(frame["power"], contrast=True, efficiency_error="1e-5", reference=ref)
                yield mode+str(drift), dict(frame, power=power)

    yield from rows(True, modes, with_level=True)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, allow_nan=False))
