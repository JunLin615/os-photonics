"""Synthetic finite calibration exposures. #1110 comment 8228445587."""
import json
import numpy as np
from flint import ctx
from annular_port import transform
from dark_port import field, design
from radius_field import model, ball
from os_photonics.radius_field import calibrated
from os_photonics.probe_counts import infer
from os_photonics.shared_reference import assess


def simulate(basis, band, rng):
    def get(dr, g):
        return field(basis, dr, g, band, 24, 16)

    slope = (get(.001, 0)-get(-.001, 0))/.002
    mode = design(target=get(0, .001), reject=[get(0, 0), slope])
    coeff = transform(24).T@mode.reshape(-1, 2)
    coeff /= np.linalg.norm(coeff)
    target = coeff[:4].ravel()
    yield None, 0, None, target, np.zeros(8), True
    for photons in (10**10, 10**12, 10**14):
        means = 10+photons*abs(target.conj()[:, None]+[1, -1, 1j, -1j])**2/2
        counts = rng.poisson(means).tolist()
        for phase in (0., 1e-5):
            fit = infer(counts=counts, photons=photons, alpha=.005, phase_error_rad=phase)
            center = np.asarray(fit["centers"])
            errors = np.asarray(fit["errors"])
            covered = bool(np.all(abs(center-target) <= errors))
            yield photons, phase, counts, center, errors, covered


def study(wave, basis, band, order, shots):
    photons, phase, counts, center, errors, covered = shots
    records = []
    for g in (0., .001):
        out = calibrated(model=model(wave, order, g), band_deg=band,
                         centers=center.reshape(-1, 2), errors=errors.astype(str).reshape(-1, 2).tolist(),
                         irradiance_W_m2=1000)
        if out["status"] != "outer_bound":
            raise ArithmeticError(out["status"])
        z, radius = ball(out["enclosure"])
        records.append(dict(center=[z.real, z.imag], radius=radius,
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
                   error=error, photons=photons, phase=phase, counts=counts, covered=covered,
                   radii=errors.tolist(), tests=tests)


if __name__ == "__main__":
    rng = np.random.default_rng(71043)
    with ctx.workprec(192):
        for wave, basis in ((532, 532), (488, 532), (488, 488)):
            for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
                for shots in simulate(basis, band, rng):
                    for order in (8, 10):
                        for row in study(wave, basis, band, order, shots):
                            print(json.dumps(row, allow_nan=False), flush=True)
