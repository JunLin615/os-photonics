"""Contrast and phase variation of a fourfold shell. #1110 comment 8237818803."""
import json
from itertools import product
import numpy as np
from os_photonics.contrast_phase import bounds, evaluate
from jones_sectoral import (BASE, models, illuminate, axial_flux, reference, material, N,
                            PHASE, phase_bounds, SHIFT, CAP)

KEYS = ["axial_N", "torque_Nm", "net_W", "other_W"]
HOLD = (.937, 1.083)


def quadratures(channels, scale):
    scaled = {key: dict(ch, terms_nm=ch["terms_nm"]*np.array([1., scale, scale**2])[:, None, None])
              for key, ch in channels.items()}
    rows = []
    for phase in PHASE:
        result = illuminate(channels=scaled, degree=2, forward=[1, 0],
                            reverse=[0, np.exp(1j*phase)])
        flux = axial_flux(radiation=result["radiation"])
        rows.append([flux[k] for k in KEYS])
    return rows


def trial(expansions, holdouts):
    samples = [np.array([quadratures(ch, t) for t in np.linspace(.9, 1.1, 5)])
               for ch in expansions]
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        ranges = [bounds(table, center, width, depth=d)
                  for table in samples for d in (2, 5)]
        outer, inner = [np.array([row[k] for row in ranges]) for k in ("outer", "inner")]
        spread = np.ptp(outer, axis=0).max(axis=0)
        slack = abs(outer[-1]-inner[-1]).max(axis=0)
        for factor, (refs, gap) in holdouts.items():
            fraction = (factor-.9)/.2
            coarse, ref = [phase_bounds(row, center, width) for row in refs]
            first, pred = [phase_bounds(evaluate(s, fraction), center, width) for s in samples]
            error = pred-ref
            shift = np.maximum.reduce([spread, slack, abs(coarse-ref).max(axis=0),
                                       abs(first-pred).max(axis=0)])
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            passed = resolved & np.all((abs(error) <= CAP) &
                                       (abs(error) <= .05*abs(ref)), axis=0)
            inside = (ref[0] >= outer[-1, 0]) & (ref[1] <= outer[-1, 1])

            def sign(a):
                return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

            yield dict(center_rad=center, half_width_rad=width, scale=factor,
                       radius_nm=BASE["radius_nm"], wavelength_nm=BASE["wavelength_nm"],
                       keys=KEYS, outer=outer[-1].tolist(), inner=inner[-1].tolist(),
                       spread=spread.tolist(), slack=slack.tolist(), heat_gap_W=float(gap),
                       shift=shift.tolist(), resolved=resolved.tolist(), inside=inside.tolist(),
                       passed=passed.tolist(), pred=pred.tolist(), ref=ref.tolist(),
                       residual=error.tolist(), ref_sign=sign(ref).tolist(),
                       pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                       range_sign=np.where(resolved, sign(outer[-1]), 0).tolist())


if __name__ == "__main__":
    held = {t: reference(BASE, lambda p: N+t*(material(p)-N), start=1) for t in HOLD}
    for item in trial(models(), held):
        print(json.dumps(item, allow_nan=False))
