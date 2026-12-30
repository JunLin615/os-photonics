"""Uniform-host flux derivatives for three representations. #1110 comment 8230681038."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.radial_sampling import directions
from os_photonics.site_sensitivity import axial
from graded_spin import geometry, R
from radial_reference import reference


@lru_cache(None)
def slopes(wave):
    def flux(d, order):
        out = reference(wave, R, d, order=order)
        power = out["absorption"]*1e-15
        return np.array([out["force"], power, power*wave/(2*np.pi*299792458e9)])

    return np.array([(flux(h, l)-flux(-h, l))/(2*h)
                     for l in (12, 16) for h in (1e-5, 5e-6)])


def trial(run, wave, n):
    axis, transverse = ([0, 0, 1], [1, 0, 0]) if wave == 532 else ([2, 1, -2], [1, -2, 0])
    case = dict(geometry(n), wavelength_nm=wave)
    sphere = case["sphere"]
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    sites = run(case)["result"]["moments"]
    out = axial(run, sphere=sphere, wavelength_nm=wave, irradiance_W_m2=1000,
                direction=axis/np.linalg.norm(axis), transverse=transverse/np.linalg.norm(transverse),
                spin=1, counter=1j, flux_gradients=True)
    assert out["ijk"] == [s["ijk"] for s in sites]
    samples = directions(sites_nm=out["points_nm"], radius_nm=R,
                         volumes_nm3=[s["material_volume_nm3"] for s in sites])
    ref = slopes(wave)
    limit = np.array([1e-26, 1e-18, 1e-33])
    shift = np.max(abs(ref-ref[-1]), axis=0)
    units = ["N", "W", "Nm"]
    for key in ("point", "shell", "matched"):
        profile = samples[key]
        row = dict(wave=wave, n=n, method=key, units=units, ref=ref.tolist(), shift=shift.tolist())
        if profile is None:
            yield dict(row, status="unresolved")
            continue
        y = np.array([out["real_"+u]@profile for u in units])
        valid = (shift <= limit) & (np.minimum(abs(ref[-1]), abs(y)) > limit)
        good = valid & (ref[-1]*y > 0) & (abs(y-ref[-1]) <= .05*abs(ref[-1]))
        yield dict(row, status="computed", slopes=y.tolist(), valid=valid.tolist(),
                   passed=good.tolist())


if __name__ == "__main__":
    with session() as worker:
        for wave in (532, 517, 607):
            for n in (6, 7, 8):
                for item in trial(worker, wave, n):
                    print(json.dumps(item, allow_nan=False), flush=True)
