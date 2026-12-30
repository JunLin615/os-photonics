"""Complete fourfold Green correction. #1110 comment 8236605751."""
import json
from itertools import product
import numpy as np
from os_photonics.green_jones import axial_flux, illuminate, nested_basis, nested_weights
from os_photonics.vector_shell import surface_stress
from jones_fourfold import G, N, R, ROT, W, WEIGHTS, CAP, SHIFT, material, phase_bounds, reference
from jones_multipath import PHASE, values

BASE = dict(radius_nm=R, wavelength_nm=W, core=N, irradiance_W_m2=1000)


def harmonic(j):
    def profile(r, u):
        return .001*(2*r-1)*(1+G*r*u)*ROT**j*(r*np.sqrt(1-u*u))**abs(j)
    return profile


def models(base=BASE):
    for order, radial, polar in ((17, 32, 30), (19, 36, 34)):
        layers = nested_basis(**base, harmonics={j: harmonic(j) for j in WEIGHTS},
                              order=order, radial=radial, polar=polar)
        yield nested_weights(expansion=layers, weights=WEIGHTS)


def trial():
    refs, gap = reference(BASE, material, start=1)
    rows, edges = [], []
    for channels in models():
        readings = [[], [], []]
        edges.append([])
        for phi in PHASE:
            a = illuminate(channels=channels, degree=2, forward=[1, 0],
                           reverse=[0, np.exp(1j*phi)])
            edges[-1].append(a["power_W"][abs(a["m"]) == 17].sum())
            flux = axial_flux(radiation=a["radiation"])
            readings[0].append([flux[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")])
            for i, (scale, count) in enumerate(((1.6, 24), (2.2, 28)), 1):
                a.update(surface_stress(radiation=a["radiation"], energy=True,
                                        surface_nm=scale*R, polar=count, azimuth=2*count+1))
                readings[i].append(values(a))
        rows.extend(readings)
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        low, ref = [phase_bounds(x, center, width) for x in refs]
        bounds = np.array([phase_bounds(x, center, width) for x in rows])
        edge = np.array([phase_bounds(x, center, width) for x in edges])
        pred = bounds[-1]
        shift = np.maximum(abs(low-ref), np.ptp(bounds, axis=0)).max(axis=0)
        resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
        error = pred-ref
        passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)

        def sign(v):
            return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

        yield dict(radius_nm=R, wavelength_nm=W, center_rad=center, half_width_rad=width,
                   keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=gap,
                   ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                   ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                   edge17_W=edge.tolist(), ref_shift=abs(low-ref).max(axis=0).tolist(),
                   order_shift=abs(bounds[:3]-bounds[3:]).max(axis=(0, 1)).tolist(),
                   shift=shift.tolist(), resolved=resolved.tolist(), passed=passed.tolist())


if __name__ == "__main__":
    for row in trial():
        print(json.dumps(row, allow_nan=False))
