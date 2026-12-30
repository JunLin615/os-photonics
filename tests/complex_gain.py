"""Run after installation. Shared calibration and boundary controls."""
from os_photonics.complex_gain import compare


def row(x, y, radius, split="fit", prediction=(1,0)):
    return dict(split=split, predicted=prediction, observed=[x,y], error=radius)


def check(*items):
    return compare(source="synthetic", gain_center=[0,0], gain_error=2,
                   readings=list(items))


a = row(0, 0, 1)
b = row(2, 0, 1, "holdout")
assert check(a,b)["joint_gain"] == [1,0]
assert check(a, row(2.0000000000000004,0,1,"holdout"))["status"] == "holdout_mismatch"
assert check(row(0,1,0,prediction=(0,1)), b)["joint_gain"] == [1,0]
assert check(row(0,1,0,prediction=(0,0)), b)["status"] == "fit_mismatch"
assert check(row(0,1,1,prediction=(0,0)), b)["status"] == "not_excluded"
assert check(a,b,row(-2,0,1,"holdout"))["status"] == "holdout_mismatch"
# Pairwise overlap without a common point.
r = check(row(-.9,0,1), row(.9,0,1), row(0,1.55,1,"holdout"))
assert r["status"] == "holdout_mismatch"
assert check(row(-.9,0,1), row(.9,0,1), row(0,1.4,1,"holdout"))["joint_gain"]
r = check(row(1,0,0), row(-1,0,0), b)
assert r["independent_fit"] and r["status"] == "fit_mismatch"
