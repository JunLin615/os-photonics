"""How precise must synthetic extrema be? #1110 comment 8237995053."""
import json
import numpy as np
from os_photonics.contrast_phase import fit_extrema
from jones_compatibility import (WINDOWS, extrema, BASE, profile, material, N,
                                 KEYS, SHIFT, reference, HELD)
from jones_contrast import quadratures, models


def trial(expansions, independent, control):
    for green, channels in zip((17, 19), expansions):
        table = [quadratures(channels, t) for t in np.linspace(.9, 1.1, 5)]
        for truth, (refs, gap) in ((HELD, independent), ((HELD[0],)*2, control)):
            for shell, ref in zip((15, 17), refs):
                readings = extrema(ref)
                result = fit_extrema(table, WINDOWS, readings, SHIFT,
                                     tolerance=.01, max_splits=128)
                multiplier = .9+.2*result["fraction"]
                direct = extrema(quadratures(channels, multiplier))
                residual = direct-readings
                measured_upper = float((abs(residual)/SHIFT).max())
                yield dict(result, green=green, shell=shell, truth=truth, windows=WINDOWS,
                           multiplier=multiplier, direct_upper=measured_upper, keys=KEYS,
                           heat_gap_W=float(gap), ref=readings.tolist(), pred=direct.tolist(),
                           residual=residual.tolist(), checked=bool(result["resolved"] and
                           0 <= measured_upper-result["lower"] <= .01 and gap <= SHIFT[2]))


if __name__ == "__main__":
    control = reference(BASE, lambda p: N+HELD[0]*(material(p)-N), start=1)
    independent = reference(BASE, profile, start=1)
    for row in trial(models(), independent, control):
        print(json.dumps(row, allow_nan=False))
