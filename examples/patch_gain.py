"""Post-hoc gain robustness of a synthetic cross-pump forecast."""
from fractions import Fraction as Q
from os_photonics import session
from patch_observable import rectangle
from os_photonics.patch_gain import patch_gain
from patch_pumps import TRAIN, observation, influence, pump, reference


def control():
    square = rectangle(0, 1)
    sensor = dict(square, source="analytic", unit="K", heat_per_W=[1]*4,
                  force_per_N=[[0]*3]*4,
                  absolute_error=dict(heat_per_W=[1]*4, force_per_N=[[0]*3]*4))
    row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    training = [dict(row, gain_group="a", interval=[1, 1.25])]
    for key, exact in (("a", (1, 1.25)), ("b", (.5, 6))):
        limits = dict(a=[.5, 2])
        if key == "b":
            limits["b"] = [1, 3]
        output = patch_gain(sensitivity=sensor, observations=training,
                            forecast=dict(row, gain_group=key), gain_limits=limits)
        assert output["outer"][0] <= exact[0] <= output["inner"][0] <= exact[0]+1e-10
        assert exact[1]-1e-10 <= output["inner"][1] <= exact[1] <= output["outer"][1]
        for witness in output["witnesses"]:
            coeff = list(map(Q, witness["heat_per_W"]))
            avg = sum(w*c for w, c in zip((2, 1, 2, 1), coeff))/6
            assert 1 <= avg*Q(witness["gains"]["a"]) <= Q(5, 4)
            lo, hi = witness["predicted"]
            assert lo <= avg*Q(witness["gains"][key]) <= hi
    try:
        patch_gain(sensitivity=sensor, observations=training, forecast=dict(row, gain_group="a"),
                   gain_limits=dict(a=[0, 2]))
    except ValueError:
        pass
    else:
        raise AssertionError("zero gain accepted")


def study(run):
    sensor = influence(8)
    second, test = pump(450, run), pump(700, run)
    train = [dict(observation(w), gain_group="first") for w in TRAIN]
    target = reference(test)
    for second_key, test_key in (("first", "first"), ("first", "test"), ("second", "test")):
        training = train+[dict(second, gain_group=second_key, interval=reference(second))]
        limits = {key: [.97, 1.03] for key in ("first", second_key, test_key)}
        result = patch_gain(sensitivity=sensor, observations=training, forecast=dict(test, gain_group=test_key),
                            gain_limits=limits)
        print(limits, result["status"], result.get("inner"), result.get("outer"), flush=True)
        assert result["status"] == "computed"
        assert max(abs(a-b) for a, b in zip(result["inner"], result["outer"])) < 1e-20
        worst = max(abs(x/y-1) for x in result["outer"] for y in target)
        print("Relative upper estimate", worst, flush=True)
        if test_key == "first":
            assert worst <= .05
        else:
            assert min(abs(result["inner"][0]/y-1) for y in target) > .05
        if second_key == "first":
            # Endpoints when both training rows have a common multiplier.
            first, other = training[5]["interval"], training[-1]["interval"]
            ideal = [1.68*first[i]-.68*other[1-i] for i in (0, 1)]
            if test_key != "first":
                ideal = [ideal[0]*1.03/.97, ideal[1]*.97/1.03]
            assert max(abs(x-y) for x, y in zip(ideal, result["outer"])) < 1e-20


if __name__ == "__main__":
    control()
    with session() as run:
        study(run)
