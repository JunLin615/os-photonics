"""Shared unknown phase zero from sparse readings. #1110 comment 8238034558."""
import json
import numpy as np
from os_photonics.contrast_phase import fit_frames
from jones_compatibility import (BASE, profile, material, N, tables, phase_bounds,
                                 KEYS, SHIFT, reference, HELD)
from jones_contrast import quadratures, models

ZERO = .013


def read(rows, phases, offset):
    return np.array([phase_bounds(rows, angle+offset, 0.)[0] for angle in phases])


def trial(expansions, grids, independent, control, *, pair_support=False):
    for order, channels, (_, direct) in zip((17, 19), expansions, grids):
        samples = [quadratures(channels, t) for t in np.linspace(.9, 1.1, 5)]
        for truth, model, (refs, gap) in ((HELD, direct, independent),
                                          ((HELD[0],)*2, quadratures(channels, HELD[0]), control)):
            for shell, ref in zip((15, 17), refs):
                for count in (1, 2, 4):
                    phases = np.arange(count)*np.pi/2
                    readings = read(ref, phases, ZERO)
                    truth_error = read(model, phases, ZERO)-readings
                    for window in ([ZERO, ZERO], [-.04, .04]):
                        fit = fit_frames(samples, phases, readings, SHIFT, offset_rad=window,
                                         tolerance=.02, max_splits=384, pair_support=pair_support)
                        t = .9+.2*fit["fraction"]
                        pred = read(quadratures(channels, t), phases, fit["offset_rad"])
                        diff = pred-readings
                        upper = float((abs(diff)/SHIFT).max())
                        yield dict(fit, green=order, shell=shell, truth=truth, multiplier=t,
                                   phases_rad=phases.tolist(), zero_rad=ZERO, search_rad=window,
                                   keys=KEYS, ref=readings.tolist(), pred=pred.tolist(),
                                   residual=diff.tolist(), truth_residual=truth_error.tolist(),
                                   heat_gap_W=float(gap), direct_upper=upper,
                                   checked=bool(fit["resolved"] and gap <= SHIFT[2] and
                                                0 <= upper-fit["lower"] <= .02))


if __name__ == "__main__":
    control = reference(BASE, lambda p: N+HELD[0]*(material(p)-N), start=1)
    independent = reference(BASE, profile, start=1)
    for row in trial(models(), tables(), independent, control):
        print(json.dumps(row, allow_nan=False), flush=True)
