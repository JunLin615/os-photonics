"""Exact exposure scale thresholds for the reference challenge. #7 8235695628."""
from fractions import Fraction as F
import json
from os_photonics.ramp_floor import alternative


def trial(sign, monitored, radius):
    shares = [F(".65"), F(".351")]
    a = F(".12")
    alt = alternative(plus_shares=shares, mode_amplitude=a, sign=sign, baseline_limit="1.02",
                      half_width=".002", sample_radius=radius if "samples" in monitored else None,
                      reference_radius=radius if "references" in monitored else None)
    assert abs(alt["mode"]) <= 1 and F(".98") <= alt["baseline"] <= F("1.02")
    for key, truth in (("samples", shares), ("references", [F(".5")]*2)):
        for row, p, direction in zip(alt[key], truth, (1, -1)):
            assert row["gain"] == alt["baseline"]+direction*a*alt["mode"]
            assert row["scale"]*row["plus"]*row["gain"] == p*(1+sign*direction*a)
            assert row["scale"]*(1-row["plus"]) == 1-p
            if key in monitored:
                assert abs(row["scale"]-1) <= radius
            if key == "references":
                assert abs(row["plus"]-p) <= F(".002")
    return alt


def study():
    for sign in (-1, 1):
        for keys in (["samples"], ["references"], ["samples", "references"]):
            l, r = F(0), F(".005")
            assert trial(sign, keys, l)["minimum_contrast"] > 0
            assert trial(sign, keys, r)["minimum_contrast"] < 0
            while r-l > F("1e-12"):
                m = (l+r)/2
                if trial(sign, keys, m)["minimum_contrast"] > 0:
                    l = m
                else:
                    r = m
            for radius in map(F, ("0", ".0005", ".001", ".002", ".005")):
                alt = trial(sign, keys, radius)
                yield dict(sign=sign, monitored=keys, zero_bracket=[l,r], radius=radius,
                           difference_W=F(".002")*alt["minimum_contrast"], **alt)


if __name__ == "__main__":
    for record in study():
        print(json.dumps(record, default=str))
