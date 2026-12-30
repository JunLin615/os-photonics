"""Independent thermal comparison versus common scales."""
from flint import arb, ctx
from os_photonics.guided_scale_chord import chord_band
from os_photonics.guided_layer_band import layer_band


def run():
    for f, status in ((".04", "exit"), (".09", "unresolved")):
        for ppm in (0, 5000):
            args = dict(segments=32, steps=12, radius_ppm=ppm)
            direct = layer_band(f, **args)
            common = chord_band(f, **args)
            assert direct["status"] == common["status"] == status
            assert direct["limit_cycles"] == common["limit_cycles"]
            assert direct["limit_s"] is None
            diff = arb(common["comparison_rise_K"])-arb(direct["comparison_rise_K"])
            if ppm:
                assert diff > 0
            else:
                assert abs(diff) < arb("1e-20")
    # The positive increment argument requires the residual to be <= 1.
    short = layer_band("1e8", radius_ppm=0, segments=32, steps=12)
    assert short["status"] == "unresolved" and short["limit_cycles"] is None
    assert "youngest" in short["reason"]


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
