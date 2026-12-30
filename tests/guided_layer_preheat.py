"""Replay original one-step preheat and update intermediate absorption floors."""
from flint import arb, ctx
from os_photonics.guided_layer_band import layer_band


def run():
    case = dict(max_ratio=".09", radius_ppm=5000, segments=32, steps=12)
    original = layer_band(**case)
    assert original == layer_band(**case, preheat=1)
    assert abs(arb(original["comparison_rise_K"])-arb("16.956237973490752858")) < arb("1e-17")
    previous = original
    for p in (4, 16):
        result = layer_band(**case, preheat=p)
        assert result["status"] == "unresolved" and result["limit_cycles"] is None
        assert arb(result["comparison_rise_K"]) > arb(previous["comparison_rise_K"])
        previous = result
    for p in (False, 0, 1.0):
        try:
            layer_band(**case, preheat=p)
        except ValueError:
            continue
        raise AssertionError(p)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
