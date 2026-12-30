"""Synthetic independent orthogonal calibrations. #1110 comment 8228396119."""
import json
from flint import ctx
import numpy as np
from annular_port import transform
from dark_port import field, design
from radius_field import model, ball
from os_photonics.radius_field import calibrated
from os_photonics.shared_reference import assess


def study(wave, basis, band, order):
    def get(dr, g):
        return field(basis, dr, g, band, 24, 16)

    slope = (get(.001, 0)-get(-.001, 0))/.002
    mode = design(target=get(0, .001), reject=[get(0, 0), slope])
    coeff = transform(24).T@mode.reshape(-1, 2)
    coeff /= np.linalg.norm(coeff)
    for k in (2, 4, 8, 12):
        for delta in ("1e-7", "1e-5"):
            records = []
            for g in (0., .001):
                out = calibrated(model=model(wave, order, g), band_deg=band, centers=coeff[:k],
                                 errors=[(delta, delta)]*k, irradiance_W_m2=1000)
                if out["status"] != "outer_bound":
                    raise ArithmeticError(out["status"])
                z, radius = ball(out["enclosure"])
                terms = {key: float(out[key].upper()) for key in
                         ("measured", "unseen", "angular_tail", "spare_norm")}
                records.append(dict(center=[z.real, z.imag], radius=radius, **terms,
                                    norm=np.nextafter(float(out["norm_upper"]), np.inf)))
            for error in (0., 1e-5):
                disks = []
                for r in records:
                    a, e = complex(*r["center"]), r["radius"]
                    disks.append([(a, e+.001*(abs(a)+e)+error*r["norm"])])
                tests = [assess(first=disks[0], second=disks[1], wavelength_nm=wave, efficiency=.7,
                                seconds=s, dark_s=10, reference_W=1e-15, reference_error=.001)
                         for s in (100, 1000)]
                yield dict(wave=wave, basis=basis, band=band, order=order, fields=records,
                           error=error, k=k, delta=delta, tests=tests)


if __name__ == "__main__":
    with ctx.workprec(192):
        for wave, basis in ((532, 532), (488, 532), (488, 488)):
            for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
                for order in (8, 10):
                    for row in study(wave, basis, band, order):
                        print(json.dumps(row, allow_nan=False), flush=True)
