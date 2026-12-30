"""Nonzero angular mode challenge, #1110 comment 8224554953."""
from itertools import product
import json

import numpy as np
from os_photonics import session
from os_photonics.modal_translation import translated_power
from graded_spatial import prepare, score, KEYS, R, K, SHIFT, CAP
from graded_spectrum import radiation
from graded_contrast import uniform
from radial_reference import reference

M = np.arange(-20, 21)


def reference_modes(d, offset, count, order):
    u, w = np.polynomial.legendre.leggauss(count)
    amp = reference(532, R, d, angles_deg=np.rad2deg(np.arccos(u)), order=order)["amplitude"]
    rings = np.pi*w*np.sum(abs(amp)**2, axis=1)*1e-15/K**2
    powers = translated_power(incident_order=1, orders=M, wavelength_nm=532, offset_nm=offset,
                              polar_cosines=u, ring_power_W=rings)
    np.testing.assert_allclose(powers.sum(), rings.sum(), atol=1e-23, rtol=0)
    return powers


def trial(run, bg, n, d, axis, x):
    frame, ref, shift, sphere, solve, _, points, _, _, _ = prepare(
        run, n, d, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    p = points@frame.T

    def computed():
        out = solve()
        moments = out["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in moments])
        values = np.array([s["moment_nm3"] for s in moments])@np.array([1, 1j])
        return values@frame.T, out["absorption_nm2"]*1e-15

    full, heat = computed()
    del sphere["site_indices"]
    base, base_heat = computed()
    for vector in ([.5, 0], [.6, .8]):
        offset = np.array(vector)*R
        target = reference_modes(d, offset, 32, 16)
        sensitivity = np.linalg.norm(target-reference_modes(d, offset, 20, 12), 1)
        if not sensitivity <= SHIFT[3]:
            raise ArithmeticError("unresolved translated reference")
        ref[3] = target[M != 1].sum()
        rows = {}
        for key, source, local in (("voxel", full, heat),
                                   ("matched", full-base, heat-base_heat+bg[20]["absorption_nm2"]*1e-15)):
            def flux(count):
                def transform(k):
                    return np.exp(-1j*k@p.T)@source, None

                y, power, _ = radiation(transform, count, bg[count] if key == "matched" else None,
                                        offset=offset)
                return y[0], np.pad(power[0], 20-count)

            y, power = flux(20)
            coarse, low = flux(12)
            row = rows[key] = score(y, y-coarse, power.tolist(), local, ref)
            diff = np.linalg.norm(power-target, 1)
            change = np.linalg.norm(low-power, 1)
            row["resolved"] = bool(row["resolved"] and change <= SHIFT[3])
            row["joint"] = bool(row["resolved"] and row["joint"] and diff <= CAP[3]
                                and abs(y[3]-ref[3]) <= .05*ref[3])
            row.update(mode_l1_W=diff, mode_shift_W=change)
        yield dict(axis=axis, n=n, d=d, offset_nm=offset.tolist(), keys=KEYS,
                   ref=ref.tolist(), ref_modes_W=target.tolist(), reference_shift_W=sensitivity,
                   shift=shift.tolist(), rows=rows)


if __name__ == "__main__":
    with session() as run:
        bg = {i: uniform(run, i) for i in (12, 20)}
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 2, 5], [2, -1, 0])]:
            for d, n in product((-.001, .001), (6, 7, 8)):
                for result in trial(run, bg, n, d, axis, x):
                    print(json.dumps(result, allow_nan=False), flush=True)
