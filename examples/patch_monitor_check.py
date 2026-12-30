"""Check chained ratios and the frozen 610 nm continuum prediction."""
from fractions import Fraction as Q
from os_photonics import session
from os_photonics.patch_gain import patch_gain
from patch_monitor import predict, reference
from patch_observable import rectangle


def control():
    square = rectangle(0, 1)
    sensor = dict(square, source="analytic", unit="K", heat_per_W=[1]*4,
                  force_per_N=[[0]*3]*4,
                  absolute_error=dict(heat_per_W=[1]*4, force_per_N=[[0]*3]*4))
    row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    train = [dict(row, gain_group="a", interval=[1, 1.25]),
             dict(row, gain_group="b", interval=[0, 20])]
    args = dict(sensitivity=sensor, observations=train, forecast=dict(row, gain_group="c"),
                gain_limits={k: [.5, 3] for k in "abc"})
    ratios = [dict(numerator="b", denominator="a", interval=[1.125, 1.125]),
              dict(numerator="c", denominator="b", interval=[1.25, 1.25])]
    output = patch_gain(**args, ratios=ratios)
    assert output["status"] == "computed"
    for i, value in enumerate((1.40625, 1.7578125)):
        assert abs(output["outer"][i]-value) < 1e-10
        assert abs(output["inner"][i]-value) < 1e-10
        gains = output["witnesses"][i]["gains"]
        assert Q(gains["c"])/Q(gains["a"]) == Q(45, 32)
    ratios.append(dict(numerator="c", denominator="a", interval=[1, 1.4]))
    assert patch_gain(**args, ratios=ratios)["status"] == "incompatible"


def check(run):
    test, outputs = predict(run)
    target = reference(test)
    print("610 nm target", target)
    for i, result in enumerate(outputs):
        lo, hi = result["inner"]
        a, b = result["outer"]
        assert a <= lo <= target[0] <= target[1] <= hi <= b
        assert max(lo-a, b-hi) < 1e-20
        for endpoint in result["witnesses"]:
            g = endpoint["gains"]
            for x, y in (("610", "532"), ("532", "450"))[:i]:
                assert Q(.99) <= Q(g[x])/Q(g[y]) <= Q(1.01)
        worst = max(abs(x/y-1) for x in (a, b) for y in target)
        print("Relative upper estimate", worst)
        if i == 0:
            assert min(abs(lo/y-1) for y in target) > .05
        else:
            assert worst <= .05


if __name__ == "__main__":
    control()
    with session() as run:
        check(run)
