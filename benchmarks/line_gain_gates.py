"""Finite gate support and trigger shifts. #1110 comment 8232602489."""
from pathlib import Path
import json
import sys
import numpy as np
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import rows


def study(translation=False, skew=False, variants=None):
    rng = np.random.default_rng(61539 if skew else 61538)

    def modes(frame, n, delta=None):
        dark = n*np.array([[2, 3], [2, 3]])*1e-4

        def gain(t):
            times = t+np.array([-.1, .1])
            values = np.exp((1.5e-4 if skew else 2e-4)*times+2e-6*times**2)
            if skew and abs(t) < .1:
                return values@[.9, .1]
            return values.mean()

        def light(t, scale):
            return scale*np.array([[1, 1.000001], [1, .999999]])*[1, gain(t)]

        for sign in (1, -1):
            epochs = []
            for t in (-1, 1):
                signal = light(t+sign*.03, 5e11)
                epochs.append(dict(time_s=t, counts=rng.poisson(signal+dark, (8, 2, 2)).tolist(),
                                   dark_counts=rng.poisson(dark, (8, 2, 2)).tolist()))
            power = dict(frame["power"], contrast=True, efficiency_error="1e-5",
                         counts=rng.poisson(light(-sign*.03, n)+dark).tolist(),
                         dark_counts=rng.poisson(dark).tolist())
            if translation:
                for t, epoch in zip((-1, 1), epochs):
                    epoch["time_s"] = str(t+sign*.06)
                if variants is not None:
                    yield from variants(frame, power, sign, epochs, delta)
                    continue
                for e in (("1e-5", "1.5e-5") if skew else ("1e-5",)):
                    for name, half in (("support", ".101"), ("translated", ".001")):
                        fit = dict(before=epochs[0], after=epochs[1], curvature_s2="4e-6",
                                   balanced=True, proportional=True, support_s=[half]*3)
                        if name == "translated":
                            fit.update(translated_half_s=".1", same_weights=True)
                        settings = dict(power, calibration=fit, efficiency_error=e)
                        yield name+"/"+str(sign)+"/"+e, dict(frame, power=settings)
                continue
            for width in ("0", ".03", ".13"):
                fit = dict(before=epochs[0], after=epochs[1], curvature_s2="4e-6",
                           balanced=True, proportional=True, support_s=[width]*3)
                yield width+"/"+str(sign), dict(frame, power=dict(power, calibration=fit))

    yield from rows(True, modes, with_level=True, with_delta=variants is not None)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, allow_nan=False))
