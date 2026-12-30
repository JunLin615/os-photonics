"""Continuous spectral sign comparison. #1110 comment 8231183582."""
from decimal import Decimal
import json
from pathlib import Path
from flint import ctx, arb
from os_photonics.radial_band import force_band
from os_photonics.radial_enclosure import enclose


def trial(item, dr, dw):
    outputs = []
    for q in item["models"]:
        args = dict(item["light"], **q)
        limits = [force_band(**args, wavelength_half_nm=dw, radius_half_nm=dr,
                             disk_nm=".01", count=count) for count in (6, 8)]
        endpoints = []
        for sign in (-1, 1):
            wave = str(Decimal("532")+sign*Decimal(dw))
            radius = str(Decimal("142.08")-sign*Decimal(dr))
            y = enclose(**dict(args, wavelength_nm=wave, radius_nm=radius))["force_N"]
            assert all(v["force_N"].overlaps(y) for v in limits)
            endpoints.append(y)
        outputs.append((limits, endpoints))

    def status(values):
        floor = arb("1e-28")
        a, b = values
        if (a > floor and b < -floor) or (b > floor and a < -floor):
            return "opposite"
        if (a > floor and b > floor) or (a < -floor and b < -floor):
            return "same"
        return "unresolved"

    return dict(radius_half_nm=dr, wavelength_half_nm=dw,
                band=[status([x[0][i]["force_N"] for x in outputs]) for i in (0, 1)],
                edges=[status([x[1][i] for x in outputs]) for i in (0, 1)],
                values=outputs)


if __name__ == "__main__":
    records = json.loads((Path(__file__).resolve().parents[1]/"examples/isopower.json").read_text())
    with ctx.workprec(224):
        for i, item in enumerate(records):
            for dr, dw in [("0", ".0003"), ("0", ".0007"), ("0", ".001"), (".00005", ".0005")]:
                print(json.dumps(dict(pair=i, **trial(item, dr, dw)), default=str), flush=True)
