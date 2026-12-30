"""Net power at a force zero, protocol #1110 comment 8232496621."""
from decimal import Decimal, localcontext
import json
import sys

from flint import arb, ctx
from os_photonics.radial_enclosure import enclose


def sample(record):
    radius = record["radius_nm"]
    center = Decimal(str(record["fine"]["candidates"][0])).quantize(Decimal("1e-12"))
    omega = 2*arb.pi()*299792458000000000/532

    def flux(offset):
        d = center+offset
        if abs(d) > Decimal(".005"):
            raise ValueError("outside bound")
        core = Decimal("1.5")-17*d/32
        ref = enclose(radius_nm=radius, wavelength_nm=532, core=(str(core), ".01"),
                      edge=(str(core+d), ".01"), counter=(0, 1), irradiance_W_m2=1000,
                      order=12, steps=24, degree=72, bits=256)
        return [ref["force_N"], ref["spin_torque_Nm"]*omega]

    points = ["-1", "-.94", "-.77", "-.5", "-.17", ".17", ".5", ".77", ".94", "1"]
    powers = [flux(Decimal(t)*Decimal(".001"))[1] for t in points]
    endpoints = [flux(Decimal(t)) for t in ("-1e-9", "1e-9")]
    return dict(radius_nm=radius, center=str(center), points=points, powers_W=powers,
                endpoints=endpoints)


if __name__ == "__main__":
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        for line in sys.stdin:
            row = json.loads(line)
            if row["nodes"] == 9:
                print(json.dumps(sample(row), default=str), flush=True)
