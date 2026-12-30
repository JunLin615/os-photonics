"""Equal Poisson laws at different true contrasts. #7 8235667230."""
from fractions import Fraction as F
import json
from os_photonics.ramp_floor import alternative, zero_bracket


def study():
    for sign in (-1, 1):
        shares = [F(".65"), F(".351")]
        case = dict(plus_shares=shares, mode_amplitude=F(".12"), sign=sign, baseline_limit="1.02")
        bracket = zero_bracket(**case, upper=".002", tolerance="1e-12")
        for h in map(F, ("0", ".0005", ".002")):
            alt = alternative(**case, half_width=h)
            for key, truth in (("samples", shares), ("references", [F(".5")]*2)):
                for row, p, direction in zip(alt[key], truth, (sign, -sign)):
                    gain = 1+direction*case["mode_amplitude"]
                    assert row["scale"]*row["plus"]*row["gain"] == p*gain
                    assert row["scale"]*(1-row["plus"]) == 1-p
                    if key == "references":
                        assert abs(row["plus"]-p) <= h
            yield dict(half_width=h, zero_bracket=bracket, difference_W=F(".002")*alt["minimum_contrast"],
                       **alt)


if __name__ == "__main__":
    for record in study():
        print(json.dumps(record, default=str))
