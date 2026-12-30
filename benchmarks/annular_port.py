"""Synthetic continuous-angle receiver study, #1110 comment 8228131685."""
import json
import numpy as np
from flint import ctx
from os_photonics.radius_field import annulus
from os_photonics.shared_reference import assess
from radius_field import RADII, model, ball
from dark_port import field, design


def transform(count):
    x, w = np.polynomial.legendre.leggauss(count)
    return np.polynomial.legendre.legvander(x, 23)*np.sqrt(w[:, None]*(np.arange(24)+.5))


def study(wave, basis, band, order):
    def get(dr, g):
        return field(basis, dr, g, band, 24, 16)

    slope = (get(.001, 0)-get(-.001, 0))/.002
    mode = design(target=get(0, .001), reject=[get(0, 0), slope])
    coeff = transform(24).T@mode.reshape(-1, 2)
    records = []
    for g in (0., .001):
        out = annulus(model=model(wave, order, g), band_deg=band, receiver=coeff,
                      irradiance_W_m2=1000)
        z, radius = ball(out["enclosure"])
        norm = np.nextafter(float(out["norm_upper"]), np.inf)
        probes = []
        for n in (24, 32):
            receiver = (transform(n)@coeff).ravel()/np.linalg.norm(coeff)
            for dr in RADII:
                f = field(wave, dr, g, band, n, 16)
                probes.append([abs(np.vdot(receiver, f)-z)/radius, np.linalg.norm(f)/norm])
        records.append(dict(center=[z.real, z.imag], radius=radius, norm=norm,
                            tail=float(out["angular_tail"].upper()), ratios=probes))
    for error in (0., 1e-5):
        for calibration in (0., 1e-6, 1e-5, 1e-4):
            disks = []
            for r in records:
                a, e = complex(*r["center"]), r["radius"]
                uncertainty = error+calibration*(1.001+error)
                disks.append([(a, e+.001*(abs(a)+e)+uncertainty*r["norm"])])
            tests = [assess(first=disks[0], second=disks[1], wavelength_nm=wave, efficiency=.7,
                            seconds=s, dark_s=10, reference_W=1e-15, reference_error=.001)
                     for s in (100, 1000)]
            yield dict(wave=wave, basis=basis, band=band, order=order, fields=records,
                       error=error, calibration=calibration, tests=tests)


if __name__ == "__main__":
    with ctx.workprec(192):
        for wave, basis in ((532, 532), (488, 532), (488, 488)):
            for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
                for order in (8, 10):
                    for row in study(wave, basis, band, order):
                        print(json.dumps(row, allow_nan=False), flush=True)
