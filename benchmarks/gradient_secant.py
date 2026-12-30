"""Local continuum uniqueness near a fitted zero. #1110 comment 8232327106."""
from decimal import Decimal, localcontext
import json
import sys
from flint import arb, ctx
from os_photonics.force_curvature import bound, bracket
from os_photonics.radial_enclosure import enclose


def trial(row):
    radius = row["radius_nm"]
    root, = row["fine"]["candidates"]
    center = Decimal(str(root)).quantize(Decimal("1e-12"))
    cap = bound(radius_nm=radius, wavelength_nm=532, irradiance_W_m2=1000,
                mean_index=("1.5", ".01"), gradient_extent=".004", disk=".012", bits=256)

    def force(d, l, steps, degree, bits):
        if abs(d) > Decimal(".004"):
            raise ValueError("gradient outside curvature interval")
        core = Decimal("1.5")-17*d/32
        return enclose(radius_nm=radius, wavelength_nm=532, core=(str(core), ".01"),
                       edge=(str(core+d), ".01"), counter=(0, 1), irradiance_W_m2=1000,
                       order=l, steps=steps, degree=degree, bits=bits)["force_N"]

    for h in ("1e-6", "1e-8", "1e-9"):
        pairs = []
        for sign in (-1, 1):
            d = center+sign*Decimal(h)
            pairs.append([force(d, 10, 20, 64, 224), force(d, 12, 24, 72, 256)])
        consistent = all(a.overlaps(b) and abs(a-b) <= arb("1e-28") and
                         min(abs(a).lower(), abs(b).lower()) > arb("1e-28") for a, b in pairs)
        check = bracket(left_N=pairs[0][1], right_N=pairs[1][1], half_width=arb(h),
                        curvature_N=cap["curvature_N"], minimum_N=arb("1e-28"))
        yield dict(radius_nm=radius, center=str(center), half_width=h, bounds=cap,
                   endpoints_N=pairs, consistent=consistent, check=check,
                   certified=consistent and check["unique"])


if __name__ == "__main__":
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        for line in sys.stdin:
            record = json.loads(line)
            if record["nodes"] == 9:
                for result in trial(record):
                    print(json.dumps(result, default=str), flush=True)
