"""Dispersive phase and profile together. #1110 comment 8231767134."""
from decimal import Decimal
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_band import averages
from os_photonics.radial_enclosure import enclose


def status(values):
    a, b = values
    floor = arb("1e-28")
    if (a > floor and b < -floor) or (b > floor and a < -floor):
        return "opposite"
    if (a > floor and b > floor) or (b < -floor and a < -floor):
        return "same"
    return "unresolved"


def control(args, offset):
    x = Decimal(offset)
    inputs = {k: args[k] for k in ("radius_nm", "irradiance_W_m2", "order", "steps", "degree", "bits")}
    for k in ("core", "edge"):
        inputs[k] = [str(Decimal(a)+x*Decimal(b)) for a, b in zip(args[k], args[k+"_per_nm"])]
    inputs.update(wavelength_nm=str(Decimal(args["wavelength_nm"])+x), counter=[0, 1])
    return enclose(**inputs)["force_N"]


def rows(rms_nm=None):
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        for dispersive in (False, True):
            config = dict(pair["light"], half_nm=".05", centroid_half_nm=".0002", disk_nm=".3",
                          core_per_nm=["-.0001", ".00001"] if dispersive else [0, 0],
                          edge_per_nm=["-.00015", "-.00001"] if dispersive else [0, 0],
                          offset_rad=".1", slopes_rad_nm=[0, 2, -2, 6], count=16)
            del config["counter"]
            if rms_nm is not None:
                config["rms_nm"] = rms_nm
            inputs = [dict(config, **model) for model in pair["models"]]
            bounds = [averages(**args) for args in inputs]
            offsets = ["-.05", "0", ".05"]
            controls = [[control(args, x) for x in offsets] for args in inputs]
            for j, slope in enumerate(config["slopes_rad_nm"]):
                ranges = [b[j] for b in bounds]
                checks = []
                for row, result in zip(controls, ranges):
                    f = [v*(arb(".1")+slope*arb(x)).cos() for v, x in zip(row, offsets)]
                    assert all(result["support_N"].contains(y) for y in f)
                    mean = (f[0]+f[2])/2
                    assert all(result["centroid_N"].contains(y) for y in (f[1], mean))
                    checks.append(dict(points_N=f, mean_N=mean))
                yield dict(pair=i, dispersion=dispersive, slope=slope, inputs=inputs,
                           bounds=ranges, controls=checks, support=status([r["support_N"] for r in ranges]),
                           centroid=status([r["centroid_N"] for r in ranges]),
                           endpoints=status([r["mean_N"] for r in checks]))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
