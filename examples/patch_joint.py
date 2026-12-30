"""Synthetic monitor forecast frozen without using probe counts."""
from os_photonics import session
from os_photonics.patch_monitor_counts import solve
from patch_monitor_counts import monitor
from patch_pumps import TRAIN, observation, influence, pump, reference


def request(run):
    sensor = influence(8)
    second, test = pump(450, run), pump(488, run)
    train = [dict(observation(w), gain_group="532") for w in TRAIN]
    train.append(dict(second, gain_group="450", interval=reference(second)))
    limits = {key: [.97, 1.03] for key in ("450", "532", "488")}
    counts = monitor(2000000, .002)
    counts["frames"][2]["gain_group"] = "488"
    del counts["alpha"]
    return dict(sensitivity=sensor, observations=train, forecast=dict(test, gain_group="488"),
                gain_limits=limits, monitor=counts)


if __name__ == "__main__":
    with session() as run:
        data = request(run)
        data["monitor"]["alpha"] = .025
        result = solve(**data)
        print(result["prediction"]["outer"], result["prediction"]["inner"])
