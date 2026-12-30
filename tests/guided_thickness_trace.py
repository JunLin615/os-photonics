"""Preserve nominal traces and include thickness in the thermal mode cache."""
from flint import arb, ctx
from os_photonics.guided_layer_band import layer_band
from os_photonics.guided_layer_tail import layer_tail
from os_photonics.guided_trace_report import assess, example


def run():
    with ctx.workprec(96):
        t = arb(1)/10**5
        tail = layer_tail(t, 5000)
        assert layer_tail(t, 5000, 5000) > tail
        assert abs(layer_tail(t, 5000, 0)-tail) < arb("1e-20")
        case = dict(max_ratio=".09", radius_ppm=5000, segments=32, steps=12, phase=True)
        original = layer_band(**case)
        assert layer_band(**case, thickness_ppm=0) == original
        trial = layer_band(**case, thickness_ppm=5000)
        assert trial["status"] == "unresolved" and trial["thickness_ppm"] == 5000
        assert arb(trial["comparison_rise_K"]) < arb(original["comparison_rise_K"])
    gate = dict(example(), thickness_ppm=5000, radius_ppm=5000, phase=True)
    result = assess(**gate)
    assert result["input"] == gate and result["conditional"]["thickness_ppm"] == 5000
    try:
        assess(**dict(gate, radius_ppm=None))
    except ValueError:
        return
    raise AssertionError("nominal thermal solver accepted uncertain thickness")


if __name__ == "__main__":
    run()
