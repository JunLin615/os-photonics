"""Targeted sign change around a numerical zero. #1110 comment 8231116617."""
from decimal import Decimal
import json
from flint import ctx
from scipy.optimize import brentq
from os_photonics.isopower import compare
from isopower import approximation


def candidates(d):
    _, fine = approximation(142.08, 532, d)
    mean = brentq(lambda n: fine(n, .01)[0].real, 1.497, 1.503, xtol=1e-15)
    target = fine(mean, .01)[2].real
    for a in (mean-3e-6, mean+3e-6):
        k = brentq(lambda v: fine(a, v)[2].real-target, .009, .011, xtol=1e-15)
        base = Decimal(str(a))-Decimal(str(d))*17/32
        yield dict(core=[str(base), str(k)], edge=[str(base+Decimal(str(d))), str(k)])


def audit(pair, radius, wave):
    light = dict(radius_nm=radius, wavelength_nm=wave, irradiance_W_m2=1000,
                 counter=(0, 1), order=10, steps=20, degree=64, bits=224)
    limits = dict(force_floor_N="1e-28", power_W="1e-18", torque_Nm="1e-33", amplitude="1e-4")
    report = compare(source="synthetic equal-power pair", models=pair, light=light, limits=limits)
    return dict(models=pair, light=light, limits=limits, **report)


if __name__ == "__main__":
    with ctx.workprec(224):
        for d in (-.001, .001):
            pair = list(candidates(d))
            for r, w in [("142.08", "532"), ("142.0799", "532"), ("142.0801", "532"),
                         ("142.08", "531.999"), ("142.08", "532.001")]:
                print(json.dumps(dict(d=d, **audit(pair, r, w)), allow_nan=False), flush=True)
