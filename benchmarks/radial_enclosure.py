"""Decimal-input ball enclosure for the frozen #903 gradients."""
from flint import arb, ctx
from os_photonics.radial_enclosure import enclose


def compare(d):
    args = dict(radius_nm="142.08", wavelength_nm=532, irradiance_W_m2=1000,
                core=("1.49946875" if d > 0 else "1.50053125", ".01"),
                edge=("1.50046875" if d > 0 else "1.49953125", ".01"),
                counter=(0, 1))
    low = enclose(**args)
    high = enclose(**args, order=10, steps=20, degree=64, bits=224)
    with ctx.workprec(224):
        for key, limit in [("force_N", "1e-28"), ("spin_torque_Nm", "1e-35")]:
            a, b = low[key], high[key]
            print(d, key, a, b, "radii", a.rad(), b.rad())
            print("pass", a.rad() <= arb(limit), b.rad() <= arb(limit))
            if not a.overlaps(b):
                raise ArithmeticError("disjoint enclosures")
        f = low["force_N"]
        print("sign", "positive" if f > 0 else "negative" if f < 0 else "unresolved")


if __name__ == "__main__":
    for d in (-1, 1):
        compare(d)
