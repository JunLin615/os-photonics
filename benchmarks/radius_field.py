"""Finite angular rule with continuous radius coverage. #1110 comment 8227861103."""
from functools import lru_cache
import json
import numpy as np
from flint import acb, ctx
from os_photonics.radius_field import prepare, project
from os_photonics.shared_reference import assess
from dark_port import field, design

RADII = (-.02, -.017, -.015, -.005, 0., .005, .011, .015, .02)


@lru_cache(None)
def model(wave, order, gradient):
    return prepare(radius_nm="142.08", half_nm=".02", disk_nm=".25", wavelength_nm=wave,
                   core=("1.49946875" if gradient else "1.5", ".01"),
                   edge=("1.50046875" if gradient else "1.5", ".01"),
                   counter=(0, 1), order=order, count=order)


def ball(value):
    z = complex(float(value.real.mid()), float(value.imag.mid()))
    rad = float(abs(value-acb(z.real, z.imag)).upper())
    return z, np.nextafter(rad, np.inf)


@lru_cache(None)
def angles(wave, band):
    x, w = np.polynomial.legendre.leggauss(24)
    b, a = np.cos(np.deg2rad(band))
    mu = (b+a)/2+x*(b-a)/2
    # Match the binary64 angles actually supplied to the radial ODE.
    mu = np.cos(np.deg2rad(np.rad2deg(np.arccos(mu))))
    weights = np.sqrt(np.pi*1e-15*w*(b-a)/2)*1j*wave/(2*np.pi)
    return mu, weights


@lru_cache(None)
def norm_upper(wave, band, order, g):
    mu, w = angles(wave, band)
    bounds = []
    for x, v in zip(mu, w):
        for pair in ((v, 0), (0, v)):
            out = project(model=model(wave, order, g), cosines=[x], weights=[pair])
            bounds.append(float(abs(out["enclosure"]).upper()))
    return float(np.linalg.norm(bounds))


def study(wave, basis, band, order):
    def get(w, dr, g):
        return field(w, dr, g, band, 24, 16)

    base = get(basis, 0, 0)
    slope = (get(basis, .001, 0)-get(basis, -.001, 0))/.002
    receiver = design(target=get(basis, 0, .001), reject=[base, slope])
    mu, w = angles(wave, band)
    weights = receiver.conj().reshape(-1, 2)*w[:, None]
    records = []
    for g in (0., .001):
        out = project(model=model(wave, order, g), cosines=mu, weights=weights)
        z, radius = ball(out["enclosure"])
        direct = ball(out["direct"])[1]
        # Project first, then compare independent radial solves. No
        # tolerance is added to the computed receiver disk.
        probes = [abs(np.vdot(receiver, get(wave, dr, g))-z) for dr in RADII]
        records.append(dict(center=[z.real, z.imag], radius=radius, direct=direct,
                            tail=float(out["angular_tail"].upper()),
                            interpolation=float(out["interpolation_error"].upper()),
                            covered=[bool(d <= radius) for d in probes], peak=max(probes),
                            norm=norm_upper(wave, band, order, g)))
    for error in (0., 1e-5):
        disks = []
        for r in records:
            a, e = complex(*r["center"]), r["radius"]
            disks.append([(a, e+.001*(abs(a)+e)+error*r["norm"])])
        tests = [assess(first=disks[0], second=disks[1], wavelength_nm=wave, efficiency=.7,
                        seconds=s, dark_s=10, reference_W=1e-15, reference_error=.001)
                 for s in (100, 1000)]
        yield dict(wave=wave, basis=basis, band=band, order=order, fields=records,
                   error=error, tests=tests)


if __name__ == "__main__":
    with ctx.workprec(192):
        for wave, basis in ((532, 532), (488, 532), (488, 488)):
            for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
                for order in (8, 10):
                    for row in study(wave, basis, band, order):
                        print(json.dumps(row, allow_nan=False), flush=True)
