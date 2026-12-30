"""Shared count boxes with order ambiguity, zero channels and common dark."""
from fractions import Fraction as F

from os_photonics.shared_counts import fit

opts = dict(nominal_counts=10**8, split_error=0, relative_error=0,
            dark_means=[0, 0], dark_change=0, alpha=".01")
rows = [[10**8, 0], [0, 10**8]]
assert fit(counts=rows, red_fractions=[0, 1], **opts)["status"] == "incompatible"
r = fit(counts=rows, red_fractions=[0, 1], **opts, unknown_labels=True)
assert r["order"] == [1, 0] and r["fractions"] == ["0", "1"]
assert list(map(F, r["backgrounds"])) == [0, 0]
assert list(map(F, r["signal_counts"])) == [10**8, 10**8]

opts.update(relative_error=".1", dark_change=10)
rows = [[45_000_000, 55_000_000], [55_000_000, 45_000_000]]
for row in rows:
    assert fit(counts=[row], red_fractions=[".5"], **opts)["status"] == "compatible"
assert fit(counts=rows, red_fractions=[".5"]*2, **opts, unknown_labels=True)["status"] == "incompatible"
for bad in [dict(split_error=-1), dict(alpha=1), dict(dark_means=[1]), dict(counts=[[-1, 0]])]:
    try:
        fit(**{**opts, "counts": [[1, 0]], "red_fractions": [1], **bad})
    except ValueError:
        continue
    raise AssertionError(bad)
