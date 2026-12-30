"""Check interior quotients and compare against the unscaled step algorithm."""
from flint import arb, ctx
from os_photonics.guided_scale_band import scaled_band
from os_photonics.guided_scale_chord import chord_band, _point


def run():
    factors = [arb(9)/10, arb(11)/10]

    def decaying(chi, eta):
        return sum(q*(-chi*r/eta).exp() for q, r in [(3, 1), (5, 9), (6, 2)])

    ends = [decaying(x, factors[-1]) for x in factors]
    for dc in (arb(1), arb(5), arb(20)):
        bound = _point(dc, factors, ends)
        for j in range(91, 110):
            x = arb(j)/100
            for y in (factors[0], arb(1), factors[1]):
                assert (dc-decaying(x, y))/x > bound
    for freq in (".04", ".09"):
        args = dict(radius_ppm=0, segments=32, steps=12)
        direct = scaled_band(freq, tied=False, **args)
        trial = chord_band(freq, **args)
        assert trial["status"] == direct["status"]
        assert trial["limit_cycles"] == direct["limit_cycles"]
        # Local preheat is used immediately in chord_band, and only
        # after the next update in scaled_band. Keep both outcomes.
        expected = {".04": ("20.32141156858064951735", "20.32188712291050131833"),
                    ".09": ("17.10105922385430239953", "17.10162075602031403971")}
        a, b = expected[freq]
        assert abs(arb(direct["comparison"])-arb(a)) < arb("1e-16")
        assert abs(arb(trial["comparison_rise_K"])-arb(b)) < arb("1e-16")


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
