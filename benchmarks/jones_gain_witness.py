"""Free additive baseline and independent optical gains. #1110 comment 8235947725."""
from fractions import Fraction
import json
import sys
from os_photonics.jones_probe import gain_witness
from jones_gain import setup, disturbed, KEYS, SHIFT


def trial(row, data):
    _, held, _, probes = data
    for key, tol in zip(KEYS, SHIFT):
        args = disturbed(row, key, held, probes, .07, None)
        main = args["readings"]
        anchors = [v for _, v, _ in args["anchors"]]
        peak = max(abs(Fraction(v)) for v in [*main, *anchors])
        for sign in ((1, -1) if key in ("axial_N", "torque_Nm") else (1,)):
            first = sign*10000*peak
            out = gain_witness(readings=main, anchor_readings=anchors, power_ratio=row["ratio"],
                               gain_radius=Fraction(7, 100), squared_norm=2, first=first,
                               product=Fraction(933, 1000), inputs=held)
            passed = (out["status"] == "witness" and Fraction(out["signed_lower"]) > 0
                      and all(sign*Fraction(v) > Fraction(tol) for v in out["predictions"]))
            yield dict(radius_nm=row["table"]["radius_nm"], scale=row["scale"], fixed=row["fixed"],
                       quantity=key, sign=sign, passed=passed, readings=main, anchors=anchors, **out)


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        item = json.loads(line)
        if (item["segments"] == 8 and item["ratio"] == .875
                and item["forward_fraction"] == [.5, .5]):
            r, w = (item["table"][k] for k in ("radius_nm", "wavelength_nm"))
            if (r, w) not in cache:
                cache[r, w] = setup(r, w)
            for record in trial(item, cache[r, w]):
                print(json.dumps(record, allow_nan=False))
