"""Log gain interpolation at a signal epoch. #1110 comment 8232554128."""
from pathlib import Path
import json
import sys
import numpy as np
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import rows


def study():
    rng = np.random.default_rng(61537)

    def modes(frame, n):
        dark = n*np.array([[2, 3], [2, 3]])*1e-4
        power = dict(frame["power"], contrast=True, efficiency_error="1e-5")
        for c in (0., 2e-6, 1e-5):
            epochs = []
            for t in (-1, 1):
                signal = 5e11*np.array([[1, 1.000001], [1, .999999]])*[1, np.exp(3e-5*t+c*t*t)]
                epochs.append(dict(time_s=t, counts=rng.poisson(signal+dark, (8, 2, 2)).tolist(),
                                   dark_counts=rng.poisson(dark, (8, 2, 2)).tolist()))
            prior = dict(epochs[0], stable_gain=True, ratio_error=0)
            del prior["time_s"]
            yield "before"+str(c), dict(frame, power=dict(power, reference=prior))
            for label, limit in (("linear", 0), ("bounded", str(2*c))):
                fit = dict(before=epochs[0], after=epochs[1], curvature_s2=limit,
                           balanced=True, fixed_per_epoch=True)
                yield label+str(c), dict(frame, power=dict(power, calibration=fit))

    yield from rows(True, modes, with_level=True)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, allow_nan=False))
