"""Independent contrast of two sets of signed harmonics. #1110 comment 8237916660."""
from itertools import product
import json
import numpy as np
from os_photonics.contrast_phase import bounds, paired_bounds
from os_photonics.green_jones import nested_basis, nested_weights
from jones_contrast import BASE, phase_bounds, reference, quadratures, SHIFT, CAP, KEYS
from jones_sectoral import harmonic, WEIGHTS, G, N, ROT

HELD = (.937, 1.083)


def scaled(a, b):
    return {j: v*(a if j >= 0 else b) for j, v in WEIGHTS.items()}


def profile(p):
    r = np.linalg.norm(p, axis=-1)
    u = ROT*(p[..., 0]+1j*p[..., 1])
    change = sum(v*(u if j >= 0 else u.conj())**abs(j) for j, v in scaled(*HELD).items())
    return N+.001*np.maximum(0, 2*r-1)*(1+G*p[..., 2])*change


def tables():
    levels = np.linspace(.9, 1.1, 5)
    for n, r, h in ((17, 32, 30), (19, 36, 34)):
        layers = nested_basis(**BASE, harmonics={j: harmonic(j) for j in WEIGHTS},
                              order=n, radial=r, polar=h)
        def flux(a, b):
            channels = nested_weights(expansion=layers, weights=scaled(a, b))
            return quadratures(channels, 1.)
        yield np.array([[flux(a, b) for b in levels] for a in levels]), flux(*HELD)


def trial(grids, refs, gap):
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        independent, shared, held = [], [], []
        for table, direct in grids:
            diagonal = table[np.arange(5), np.arange(5)]
            held.append(phase_bounds(direct, center, width))
            for depth in (2, 4):
                independent.append(paired_bounds(table, center, width, depth=depth))
                shared.append(bounds(diagonal, center, width, depth=depth))
        coarse, ref = [phase_bounds(a, center, width) for a in refs]
        pred = held[-1]
        residual = pred-ref
        spread = np.maximum(abs(coarse-ref), abs(held[0]-pred))
        for estimates in (independent, shared):
            outer = np.array([row["outer"] for row in estimates])
            spread = np.maximum(spread, np.ptp(outer, axis=0))
            spread = np.maximum(spread, abs(outer[-1]-estimates[-1]["inner"]))
        shift = spread.max(axis=0)
        resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
        passed = resolved & np.all((abs(residual) <= CAP) &
                                   (abs(residual) <= .05*abs(ref)), axis=0)

        def sign(a):
            return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

        def covers(a, b, tol=0):
            return ((a[0]-tol <= b[0]) & (b[1] <= a[1]+tol)).tolist()

        both = independent[-1]["outer"]
        same = shared[-1]["outer"]
        yield dict(radius_nm=BASE["radius_nm"], wavelength_nm=BASE["wavelength_nm"],
                   center_rad=center, half_width_rad=width, scales=HELD, keys=KEYS,
                   ref=ref.tolist(), pred=pred.tolist(), residual=residual.tolist(),
                   heat_gap_W=float(gap), shift=shift.tolist(), resolved=resolved.tolist(),
                   passed=passed.tolist(), ref_sign=sign(ref).tolist(),
                   pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                   shared=same.tolist(), independent=both.tolist(),
                   independent_inner=independent[-1]["inner"].tolist(),
                   shared_inside=covers(both, shared[-1]["inner"], SHIFT),
                   held_in_shared=covers(same, ref), held_in_independent=covers(both, ref),
                   range_sign=np.where(resolved, sign(both), 0).tolist())


if __name__ == "__main__":
    for item in trial(list(tables()), *reference(BASE, profile, start=1)):
        print(json.dumps(item, allow_nan=False))
