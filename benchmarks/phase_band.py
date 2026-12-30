"""Phase variation at fixed amplitude. #1110 comment 8231375122."""
from decimal import Decimal
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from os_photonics.radial_band import phase_bounds, force_band
from os_photonics.radial_enclosure import enclose
from os_photonics.spherical_layers import standing, coefficients
from os_photonics.vacuum_stress import integrate


def control(q):
    core, edge = [complex(*map(float, q[key])) for key in ("core", "edge")]
    args = dict(wavelength_nm=532, radii_nm=142.08*np.linspace(.5, 1, 257),
                order=16, indices=core+(edge-core)*np.r_[0., (np.arange(256)+.5)/256])
    a, b = coefficients(**args)
    terms = [dict(l=l, a=[u.real, u.imag], b=[v.real, v.imag])
             for l, (u, v) in enumerate(zip(a, b), 1)]
    rows = []
    for delta in (0., .01, -.01, .1, -.1, .3, -.3, .6, -.6):
        z = 1j*np.exp(1j*delta)
        far = standing(**args, nodes=28, angles_deg=[90], spin=1, counter=z,
                       irradiance_W_m2=1000)["axial_N"]
        stress = integrate(source="synthetic", terms=terms, wavelength_nm=532,
                           counter=[z.real, z.imag], direction=[0, 0, 1], polarization=[1, 0, 0],
                           jones=np.eye(2)/np.sqrt(2), object_nm=142.08, surface_nm=1.4*142.08,
                           nodes=28, irradiance_W_m2=1000)["longitudinal_N"]
        if not rows:
            center = far
        target = center*np.cos(delta)
        rows.append(dict(delta=delta, far_N=far, stress_N=stress, predicted_N=target,
                         passed=bool(max(abs(far-target), abs(stress-target)) <= 1e-28)))
    return rows


def status(a, b):
    floor = arb("1e-28")
    if (a > floor and b < -floor) or (b > floor and a < -floor):
        return "opposite"
    if (a > floor and b > floor) or (a < -floor and b < -floor):
        return "same"
    return "unresolved"


def study(pair, width):
    def model(q):
        args = dict(pair["light"], **q)
        bounds = force_band(**args, count=12, disk_nm=".1", radius_half_nm=0,
                            wavelength_half_nm=width, centroid_half_nm=".0002")
        endpoints = [enclose(**dict(args, wavelength_nm=str(Decimal(532)+s*Decimal(width))))["force_N"]
                     for s in (-1, 1)]
        return bounds, endpoints

    data = list(map(model, pair["models"]))
    for delta in (".01", ".1", ".3", ".6"):
        bounds = [phase_bounds(support_N=y["force_N"], average_N=y["centroid_N"], error_rad=delta)
                  for y, _ in data]
        witnesses = []
        for i in (0, 1):
            samples = [(e[i]*arb(delta).cos()+e[1-i])/2 for _, e in data]
            assert all(b["varying_N"].overlaps(s) for b, s in zip(bounds, samples))
            witnesses.append(dict(shifted=i, means_N=samples, status=status(*samples)))
        yield dict(width_nm=width, delta=delta, common=status(*(b["common_N"] for b in bounds)),
                   varying=status(*(b["varying_N"] for b in bounds)),
                   bounds=bounds, witnesses=witnesses)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    with ctx.workprec(224):
        for i, pair in enumerate(json.loads(path.read_text())):
            print(json.dumps(dict(pair=i, controls=list(map(control, pair["models"])))))
            for width in (".001", ".01", ".05"):
                for row in study(pair, width):
                    print(json.dumps(dict(pair=i, **row), default=str), flush=True)
