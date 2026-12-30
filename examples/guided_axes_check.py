"""Score frozen mixed-pole predictions with the separated continuum solution."""
import json
import sys
import numpy as np
from os_photonics.guided_refine import refine_axes
from guided_axes import PEAK, RATIOS
from guided_transverse import exact


def control():
    def triple(x, z):
        d = 1j+2*x*x-3*z*z+4*x*x*z*z
        term = (1+x*x+z*z)/d
        return term+2*x*x-z*z, term, d
    data = dict(fine=triple(.5, .5), coarse_xy=triple(1, .5), coarse_z=triple(.5, 1))
    assert abs(refine_axes(**data)["projected"]+1j) > .01
    assert abs(refine_axes(**data, coarse_both=triple(1, 1))["projected"]+1j) < 1e-12
    for d in (4, float("inf")):
        try:
            refine_axes(fine=(1, 0, 1), coarse_xy=(1, 0, d), coarse_z=(1, 0, 1))
        except ValueError:
            pass
        else:
            raise AssertionError("unresolved extrapolation accepted")


def split(case, method):
    hz = case["hz"]
    full, pole, d = exact(hz, 48)
    assert max(abs(a[0]/b[0]-1) for a, b in zip(exact(hz, 24)[:2], (full, pole))) <= 1e-9
    channels = case["channels"]
    def pair(key):
        return np.array([complex(*v[method][key]) for v in channels])
    if method == "raw":
        parts = [np.array([complex(*v["raw"]) for v in channels])-full]
    elif method == "direct":
        method = "tensor"
        parts = [pair("direct")-full]
    else:
        projected, background = pair("projected"), pair("background")
        retuned = pair("numerator")/d
        parts = [projected-full, projected-background-retuned, retuned-pole, background-(full-pole)]
        assert np.allclose(parts[0], sum(parts[1:]), rtol=1e-9, atol=1e-29)
    parts = np.asarray(parts)
    errors = np.column_stack([parts/full, parts.sum(axis=1)/full.sum()])
    if not np.isfinite(errors).all():
        raise ValueError("unresolved relative error")
    return errors


def report(rows):
    assert [(r["n"], r["hz"]) for r in rows] == [(n, PEAK*r) for n in (8, 12) for r in RATIOS]
    for n in (8, 12):
        for method in ("raw", "direct", "diagonal", "additive", "tensor"):
            errors = np.array([split(r, method) for r in rows if r["n"] == n])
            for ratio, e in zip(RATIOS, errors):
                print(n, ratio, method, e)
            passed = abs(errors) <= .05
            print("counts", n, method, passed[:, 0].sum(axis=0), passed[:, 0].all(axis=1).sum(),
                  passed.all(axis=(1, 2)).sum(), "max", abs(errors).max(axis=(0, 2)))


if __name__ == "__main__":
    control()
    report(json.load(sys.stdin))
