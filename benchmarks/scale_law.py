"""Equal means under color-dependent reference-to-sample drift. #7 8237218518."""
from fractions import Fraction as F
import json
from os_photonics.ramp_floor import alternative

SHARES = [F(".65"), F(".351")]
HALF = F(1, 2)
A = F(".12")


def trial(sign, radius):
    alt = alternative(plus_shares=SHARES, mode_amplitude=A, sign=sign,
                      baseline_limit="1.02", half_width=".002", ratio_radius=radius)
    assert F(".98") <= alt["baseline"] <= F("1.02") and abs(alt["mode"]) <= 1
    for index, p in enumerate(SHARES):
        sample, ref = alt["samples"][index], alt["references"][index]
        slope = (1-2*index)*A
        assert abs(ref["scale"]/sample["scale"]-1) <= radius
        assert abs(ref["plus"]-HALF) <= F(".002")
        for row, share in ((sample, p), (ref, HALF)):
            assert row["gain"] == alt["baseline"]+slope*alt["mode"]
            assert row["scale"]*row["gain"]*row["plus"] == (1+sign*slope)*share
            assert row["scale"]*(1-row["plus"]) == 1-share
            def count_means(scale, gain, plus):
                dark = (F(".02"), F(".03"))
                net = (scale*gain*plus, scale*(1-plus))
                return tuple(x+y for x, y in zip(net, dark))+tuple(4*y for y in dark)
            assert count_means(1, 1+sign*slope, share) == count_means(**row)
    return alt


def study():
    sensitivity = sum(p*(1-p)/(p-HALF) for p in SHARES)
    for sign in (-1, 1):
        lo, hi = F(0), F(".005")
        assert trial(sign, lo)["minimum_contrast"] > 0 > trial(sign, hi)["minimum_contrast"]
        while hi-lo > F("1e-12"):
            mid = (lo+hi)/2
            if trial(sign, mid)["minimum_contrast"] > 0:
                lo = mid
            else:
                hi = mid
        for radius in map(F, ("0", ".0005", ".001", ".002", ".005")):
            row = trial(sign, radius)
            common = sum(SHARES)-1-radius*abs(sensitivity)
            assert common > 0
            yield dict(sign=sign, radius=radius, zero_bracket=[lo, hi],
                       difference_W=F(".002")*row["minimum_contrast"],
                       common_ratio_lower_W=F(".002")*common, **row)


if __name__ == "__main__":
    for record in study():
        print(json.dumps(record, default=str))
