"""Shared parameter test on measured-like phase extrema. #1110 comment 8237960129."""
import json
from itertools import product
import numpy as np
from os_photonics.contrast_phase import endpoint_boxes, evaluate
from jones_independent import tables, reference, profile, BASE, HELD, phase_bounds, SHIFT, KEYS
from jones_contrast import material, N

WINDOWS = list(product((np.pi/2, 0, np.pi), (.04, .4)))


def extrema(samples):
    return np.array([phase_bounds(samples, *arc) for arc in WINDOWS])


def trial(grids, independent, control):
    for depth in (5, 10):
        for order, (table, direct) in zip((17, 19), grids):
            diagonal = table[np.arange(5), np.arange(5)]
            same = evaluate(diagonal, (HELD[0]-.9)/.2)
            boxes = [endpoint_boxes(diagonal, *arc, depth=depth) for arc in WINDOWS]
            lower, upper = [np.stack([b[k] for b in boxes], axis=1) for k in ("lower", "upper")]
            for truth, prediction, (refs, gap) in ((HELD, direct, independent),
                                                    ((HELD[0],)*2, same, control)):
                for degree, ref in zip((15, 17), refs):
                    target = extrema(ref)
                    error = extrema(prediction)-target
                    for factor in (1, 10, 100, 1000):
                        tol = factor*SHIFT
                        possible = (lower <= target+tol) & (target-tol <= upper)
                        keep = possible.all(axis=(1, 2, 3))
                        yield dict(scales=truth, depth=depth, green=order, shell=degree,
                                   heat_gap_W=float(gap), keys=KEYS, windows=WINDOWS,
                                   multiplier=factor, tolerance=tol.tolist(),
                                   ref=target.tolist(), residual=error.tolist(),
                                   truth_inside=(abs(error) <= tol).all(axis=(0, 1)).tolist(),
                                   single_window=possible.all(axis=(2, 3)).any(axis=0).tolist(),
                                   single_key=possible.all(axis=(1, 2)).any(axis=0).tolist(),
                                   surviving=int(keep.sum()), status="unresolved" if keep.any()
                                   else "excluded")


if __name__ == "__main__":
    control = reference(BASE, lambda p: N+HELD[0]*(material(p)-N), start=1)
    independent = reference(BASE, profile, start=1)
    for row in trial(list(tables()), independent, control):
        print(json.dumps(row, allow_nan=False))
