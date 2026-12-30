"""Installed shared gate-law controls, including a constant-only solution."""
from fractions import Fraction as F

from os_photonics.shared_law import match
from os_photonics.split_law import match_gates

opts = dict(nominal_counts=1000, split_error=0, relative_error=".1",
            dark_means=[2, 3], dark_change=0)
pair = dict(first=[".2", ".8"], second=[".21", ".79"])
assert match_gates(**pair, **opts)["equal"]
assert not match(**pair, **opts, unknown_labels=True)["equal"]
assert not match(first=[0, 1], second=[1, 0], **opts)["equal"]
r = match(first=[0, 1], second=[1, 0], unknown_labels=True, **opts)
assert r["equal"] and r["order"] == [1, 0] and r["witness"]["kind"] == "affine"
r = match(first=[".5", ".5"], second=[".51", ".51"], **opts)
assert r["witness"]["kind"] == "constant"
# x=.9*y. Blue drift of exactly 100 counts is needed
# at minimum admissible first efficiency 1 (.9/.9).
scaled = dict(first=[0, ".9"], second=[0, 1])
assert match(**scaled, **dict(opts, dark_change=97))["equal"]
assert not match(**scaled, **dict(opts, dark_change=97-F(1, 10**20)))["equal"]
for case in [dict(first=[]), dict(second=[1, 2]), dict(split_error=-1),
             dict(relative_error=1), dict(dark_means=[1]), dict(unknown_labels=0)]:
    try:
        match(**{**pair, **opts, **case})
    except ValueError:
        continue
    raise AssertionError(case)
