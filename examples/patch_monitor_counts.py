"""Count budgets for a known synthetic 610 nm probe comparison."""
from os_photonics import session
from os_photonics.patch_monitor_counts import solve, prepare
from patch_pumps import TRAIN, observation, influence, pump, reference


LIMITS = {key: [.97, 1.03] for key in ("450", "532", "610")}


def monitor(n, error):
    return dict(source="fixed synthetic count totals", kind="synthetic", simultaneous=True,
                unsaturated=True, stable_background=True, common_scale=True, linear_poisson=True,
                alpha=.05, frames=[dict(gain_group=key, count=n+100, dark_count=1000,
                                        duration_ratio=10, response=[n*(1-error), n*(1+error)])
                                   for key in LIMITS])


def control():
    trial = monitor(2000000, .002)
    for flag in ("simultaneous", "unsaturated", "stable_background", "common_scale", "linear_poisson"):
        assert prepare(**dict(trial, **{flag: False}), gain_limits=LIMITS)["status"] == "unresolved"
    trial["frames"][0]["count"] *= 2
    assert prepare(**trial, gain_limits=LIMITS)["status"] == "incompatible"
    # Zero observed on and off do not establish zero incident intensity.
    for row in trial["frames"]:
        row.update(count=0, dark_count=0)
    report = prepare(**trial, gain_limits=LIMITS)
    assert report["status"] == "prepared"
    for row in report["ratios"]:
        assert row["interval"][0] <= .97/1.03 <= 1.03/.97 <= row["interval"][1]


def study(run):
    sensor = influence(8)
    second, test = pump(450, run), pump(610, run)
    train = [dict(observation(w), gain_group="532") for w in TRAIN]
    train.append(dict(second, gain_group="450", interval=reference(second)))
    target = reference(test)
    for count, error in ((200, .002), (20000, .002), (2000000, .002), (2000000, .03)):
        report = solve(sensitivity=sensor, observations=train,
                       forecast=dict(test, gain_group="610"), gain_limits=LIMITS,
                       monitor=monitor(count, error))
        assert report["status"] == "computed"
        result = report["prediction"]
        worst = max(abs(x/y-1) for x in result["outer"] for y in target)
        assert max(abs(a-b) for a, b in zip(result["inner"], result["outer"])) < 1e-20
        if count == 2000000 and error == .002:
            assert worst <= .05
        else:
            assert min(abs(result["inner"][0]/v-1) for v in target) > .05
        print(count, error, report["monitor"]["ratios"][0], result["outer"],
              result["inner"], worst, flush=True)


if __name__ == "__main__":
    control()
    with session() as run:
        study(run)
