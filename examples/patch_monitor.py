"""Synthetic relative power monitoring for a fourth pump wavelength."""
from os_photonics import session
from os_photonics.patch_gain import patch_gain
from patch_pumps import TRAIN, observation, influence, pump, reference


def predict(run):
    sensor = influence(8)
    second, test = pump(450, run), pump(610, run)
    train = [dict(observation(w), gain_group="532") for w in TRAIN]
    train.append(dict(second, gain_group="450", interval=reference(second)))
    limits = {key: [.97, 1.03] for key in ("450", "532", "610")}
    ratios = [dict(numerator=i, denominator=j, interval=[.99, 1.01])
              for i, j in (("610", "532"), ("532", "450"))]
    outputs = []
    for count in range(3):
        r = patch_gain(sensitivity=sensor, observations=train, forecast=dict(test, gain_group="610"),
                       gain_limits=limits, ratios=ratios[:count])
        print(count, r["status"], r.get("outer"), r.get("inner"), flush=True)
        outputs.append(r)
    return test, outputs


if __name__ == "__main__":
    with session() as run:
        predict(run)
